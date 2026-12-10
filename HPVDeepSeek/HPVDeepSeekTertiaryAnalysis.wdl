version 1.0

task DetectHPVIntegrationBreakpoints {
    input {
        String output_basename
        File bam
        File bai

        Int cpu = 1
        Int memory_gb = 256
        Int disk_size_gb = ceil((2.5 * size(bam, "GiB")) + 50)
    }

    command <<<
        python /breakpoint_detector-v3.7.py ~{output_basename} ~{bam} .
    >>>

    output {
        File analysis_log = "~{output_basename}_analysis_log.txt"
        File breakpoints = "~{output_basename}_breakpoints.txt"
        File detailed_integration_summary = "~{output_basename}_detailed_integration_summary.txt"
        File integration_breakpoints = "~{output_basename}_integration_breakpoints.txt"
        File integration_summary = "~{output_basename}_integration_summary.txt"
    }

    runtime {
        cpu: cpu
        memory: "~{memory_gb} GiB"
        disks: "local-disk ~{disk_size_gb} HDD"
        docker: "us-central1-docker.pkg.dev/broad-gp-hydrogen/hydrogen-dockers/kockan/breakpoint_detector@sha256:6795ccbcfa825c39cdd5a11ddac89673c445ef73266fcd7a7b0fb0f7f0001550"
    }
}

# Check HPV16_Ref coverage
# Make MSA & phyml tree
# A sublineage is only called for samples that are HPV16-positive by the pipeline's own definition,
# i.e. HPV16_Ref is marked Is_Reportable in hpv_status (>= 4 duplex reads, see DetermineHPVStatus).
# The simplex read count is deliberately not a gate: simplex reads include index-hopped reads, which
# do not make a sample HPV16-positive.
task Sublineages {
    input {
        String output_basename
        File bam
        File bai
        File reference
        File hpv16_sublineages
        File hpv_status

        Int cpu = 4
        Int memory_gb = 32
        Int disk_size_gb = ceil((3 * size(bam, "GiB")) + 50)
    }

    command <<<
        # Is HPV16 reportable for this sample? hpv_status holds one row per genotype with >0 duplex
        # reads, so an absent HPV16_Ref row means no HPV16 duplex reads at all. Anything we cannot
        # read as a reportable HPV16 row - missing row, missing column, unreadable file - leaves
        # REPORTABLE unset and the sample is reported as HPV16_not_reportable rather than failing.
        REPORTABLE=$(awk -F'\t' '
            NR == 1 {
                for (i = 1; i <= NF; i++) { col[$i] = i }
                if (!("HPV_Genotype" in col) || !("Is_Reportable" in col)) {
                    print "WARNING: hpv_status has no HPV_Genotype / Is_Reportable column" > "/dev/stderr"
                    exit 0
                }
                next
            }
            $col["HPV_Genotype"] == "HPV16_Ref" { print tolower($col["Is_Reportable"]) }
        ' ~{hpv_status})
        REPORTABLE=${REPORTABLE:-absent}

        if [ "$REPORTABLE" != "true" ]; then
            LINE="~{output_basename},~{output_basename},HPV16_not_reportable,NA,NA,NA,NA,NA,NA,NA"
            echo "run_id,library_id,closest_sublineage,patristic_distance,call_basis,sister_group,sister_support,nearest_tip,nearest_tip_distance,lineage_margin" > ~{output_basename}.sublineage_call.csv
            echo "$LINE" >> ~{output_basename}.sublineage_call.csv
            echo "HPV16 not reportable (Is_Reportable: $REPORTABLE); no sublineage call."
            touch ~{output_basename}.combo.afa ~{output_basename}.combo.phy ~{output_basename}.combo.phy_phyml_stats.txt ~{output_basename}.combo.phy_phyml_tree.txt
        else
            bcftools mpileup --max-depth 8000 -Ou -f ~{reference} -r HPV16_Ref ~{bam} | \
            bcftools call -Ou -mv | \
            bcftools norm -f ~{reference} -Oz -o ~{output_basename}.vcf.gz

            tabix ~{output_basename}.vcf.gz

            samtools faidx ~{reference} HPV16_Ref | \
            bcftools consensus ~{output_basename}.vcf.gz -o ~{output_basename}.consensus.fasta

            cat ~{output_basename}.consensus.fasta ~{hpv16_sublineages} > ~{output_basename}.combo.fasta
            muscle -threads "$(nproc)" -align ~{output_basename}.combo.fasta -output ~{output_basename}.combo.afa

            seqret -osformat2 phylip -sequence ~{output_basename}.combo.afa -outseq ~{output_basename}.combo.phy

            # -b -4: SH-like aLRT branch support, needed to judge the sample's placement.
            phyml -i ~{output_basename}.combo.phy -b -4

            touch ~{output_basename}.sublineage_call.csv
        fi
    >>>

    output {
        File multiple_sequence_alignment = "~{output_basename}.combo.afa"
        File phylip_formatted_msa = "~{output_basename}.combo.phy"
        File phylogenetic_tree_stats = "~{output_basename}.combo.phy_phyml_stats.txt"
        File phylogenetic_tree = "~{output_basename}.combo.phy_phyml_tree.txt"
        File sublineage_call = "~{output_basename}.sublineage_call.csv"
    }

    runtime {
        cpu: cpu
        memory: "~{memory_gb} GiB"
        disks: "local-disk ~{disk_size_gb} HDD"
        docker: "us-central1-docker.pkg.dev/broad-gp-hydrogen/hydrogen-dockers/kockan/hpv_sublineage@sha256:58ab0312940008db6bac0a404295f05640449112738612fedc5130c76e73b2fb"
    }
}

# Call the sublineage from the sample's position in the tree, and draw the tree with Toytree.
#
# The call is the sublineage of the sample's sister group - the clade the tree places it in -
# not the tip with the smallest patristic distance. Patristic distance to a reference includes
# that reference's own private branch, which says nothing about whether the sample belongs to
# it: a reference that has drifted far from its sublineage's ancestor repels samples that do
# belong to it. Each sublineage in the panel is represented by a single isolate, and several of
# them carry a sizeable number of positions no other reference has, so the penalty is uneven
# across sublineages. A genome carrying only some of a sublineage's markers can therefore be
# nearest to a different reference than the one the tree groups it with.
# lineage_margin < 0 marks exactly that disagreement between distance and topology.
task SublineagesDrawTree {
    input {
        String output_basename
        File phylogenetic_tree
        File sublineage_call_in

        Int cpu = 1
        Int memory_gb = 32
        Int disk_size_gb = 64
    }

    command <<<
if [ -s "~{phylogenetic_tree}" ]; then
python <<'CODE'
import re
from collections import defaultdict

import toytree
import toyplot.pdf

SAMPLE = "HPV16_Ref"      # the sample consensus is written into the MSA under this name
MIN_SUPPORT = 0.90        # SH-like aLRT below this flags the call as low support


def parse_newick(text):
    """PhyML Newick -> (adjacency, parent, children, support, tip name) keyed by node id."""
    adj = defaultdict(list); parent = {}; children = defaultdict(list)
    support = {}; name = {}
    stack = []; nxt = 1; last = None
    for tok in re.findall(r'\(|\)|,|[^(),]+', text.strip().rstrip(';')):
        if tok == '(':
            node = nxt; nxt += 1
            if stack:
                parent[node] = stack[-1]; children[stack[-1]].append(node)
            stack.append(node); last = None
        elif tok == ',':
            last = None
        elif tok == ')':
            last = stack.pop()
        else:
            lab, _, blen = tok.partition(':')
            blen = float(blen) if blen else 0.0
            if last is None:
                node = nxt; nxt += 1
                name[node] = lab; parent[node] = stack[-1]
                children[stack[-1]].append(node); last = node
            elif lab:
                support[last] = float(lab)
            if last in parent:
                adj[last].append((parent[last], blen))
                adj[parent[last]].append((last, blen))
    return adj, parent, children, support, name


def subtree_tips(node, children, name):
    if node in name:
        return [name[node]]
    return [t for c in children[node] for t in subtree_tips(c, children, name)]


def call_clade(tree_text):
    adj, parent, children, support, name = parse_newick(tree_text)
    leaf = next((k for k, v in name.items() if v == SAMPLE), None)
    if leaf is None:
        return None

    dist = {leaf: 0.0}; todo = [leaf]
    while todo:
        u = todo.pop()
        for v, blen in adj[u]:
            if v not in dist:
                dist[v] = dist[u] + blen; todo.append(v)
    dist = {name[k]: d for k, d in dist.items() if k in name and name[k] != SAMPLE}
    refs = set(dist)

    # PhyML trees are unrooted, so every internal node has three neighbours. The sample leaf
    # hangs off node P, whose other two neighbours are the groups flanking it: the subtrees
    # below P, and (when P is not the root) everything on the far side. The sister group is
    # the smaller of the two, ties broken by distance.
    P = parent[leaf]
    groups = []; node_of = {}
    for c in children[P]:
        if c == leaf:
            continue
        g = frozenset(subtree_tips(c, children, name))
        groups.append(g); node_of[g] = c
    if P in parent:
        far = frozenset(refs - set().union(*groups))
        if far:
            groups.append(far); node_of[far] = P
    sister = min(groups, key=lambda g: (len(g), min(dist[t] for t in g)))

    labels = {t.split('_', 1)[1] for t in sister}      # HPV16_A1 -> A1
    lineages = {l[0] for l in labels}                  # A1 -> A
    if len(labels) == 1:
        call, basis = sorted(labels)[0], "sublineage"
    elif len(lineages) == 1:
        call, basis = sorted(lineages)[0], "lineage"
    else:
        call, basis = "unresolved", "unresolved"

    # Support for grouping the sample with its sister is the support of the branch separating
    # {sample + sister} from the rest, which is the branch carrying the OTHER group. A sister
    # that is a single tip therefore still gets a support value.
    other = [g for g in groups if g != sister]
    sup = support.get(node_of[other[0]], "NA") if other else "NA"
    if basis in ("sublineage", "lineage") and sup != "NA" and sup < MIN_SUPPORT:
        basis = "low_support_" + basis

    nearest = min(dist, key=dist.get)
    if basis == "unresolved":
        margin = float("nan")
    else:
        lin = call[0]
        inside = [d for t, d in dist.items() if t.split('_', 1)[1][0] == lin]
        outside = [d for t, d in dist.items() if t.split('_', 1)[1][0] != lin]
        margin = (min(outside) - min(inside)) if inside and outside else float("nan")

    sister_str = "+".join(sorted(t.split('_', 1)[1] for t in sister))
    if len(sister) > 4:
        sister_str = "%d tips (%s)" % (len(sister), "".join(sorted(lineages)))

    return ["HPV16_" + call, "{:.8f}".format(min(dist[t] for t in sister)), basis, sister_str,
            str(sup), nearest.split('_', 1)[1], "{:.8f}".format(dist[nearest]),
            "{:.8f}".format(margin)]


TREE = "~{phylogenetic_tree}"
RUN = "~{output_basename}"

with open(TREE) as fh:
    fields = call_clade(fh.read())

with open(RUN + ".sublineage_call.csv", 'w') as f:
    f.write("run_id,library_id,closest_sublineage,patristic_distance,call_basis,"
            "sister_group,sister_support,nearest_tip,nearest_tip_distance,lineage_margin\n")
    if fields is not None:
        f.write(",".join([RUN, RUN] + fields) + "\n")

canvas = toytree.tree(TREE).draw(node_labels = False)[0]
toyplot.pdf.render(canvas, RUN + ".combo.phy_phyml_tree.pdf")
CODE
else
    touch ~{output_basename}.combo.phy_phyml_tree.pdf
    cat ~{sublineage_call_in} > ~{output_basename}.sublineage_call.csv
fi
    >>>

    output {
        File phylogenetic_tree_visualization = "~{output_basename}.combo.phy_phyml_tree.pdf"
        File sublineage_call = "~{output_basename}.sublineage_call.csv"
    }

    runtime {
        cpu: cpu
        memory: "~{memory_gb} GiB"
        disks: "local-disk ~{disk_size_gb} HDD"
        docker: "us-central1-docker.pkg.dev/broad-gp-hydrogen/hydrogen-dockers/kockan/hpv_toytree@sha256:9b056932890befab08c7c96e4cec884f205ceca1c7aac819d66204ea96854b7f"
    }
}

task HPVHighRiskSNPs {
    input {
        String output_basename
        File bam
        File bai
        File high_risk_snps_hpv
        File reference
        String genotype = "HPV16_Ref"

        Int cpu = 2
        Int memory_gb = 16
        Int disk_size_gb = ceil((2.5 * size(bam, "GiB")) + 50)
    }

    command <<<
        bcftools mpileup -Ou --fasta-ref ~{reference} --max-depth 800000 --regions ~{genotype} --annotate FORMAT/AD,INFO/AD,FORMAT/AD,FORMAT/ADF ~{bam} \
        | bcftools call -Ou -mv -o ~{output_basename}.vcf.gz

        echo -e "CHROM\tPOS\tREF\tALT\tQUAL\tDP\tINFO/AC\tINFO/AD\tAF" | cat - <(bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%DP\t%INFO/AC\t%INFO/AD\n' ~{output_basename}.vcf.gz \
        | awk -F'\t' '{split($8,AD,","); if (AD[1]+AD[2] == 0) AF=0; else AF=AD[2]/(AD[1]+AD[2]); print $0 "\t" AF }') > ~{output_basename}.variants.txt

        awk -F'\t' 'FNR==NR{a[$1]=$1;next} {if($2 in a) {b[FILENAME]=$2}} END{for(i in b) {print i"\t"b[i]}}' ~{high_risk_snps_hpv} ~{output_basename}.variants.txt > ~{output_basename}.hr_snps_found.txt
    >>>

    output {
        File high_risk_snps_found = "~{output_basename}.hr_snps_found.txt"
    }

    runtime {
        cpu: cpu
        memory: "~{memory_gb} GiB"
        disks: "local-disk ~{disk_size_gb} HDD"
        docker: "us.gcr.io/broad-dsde-methods/bcftools:v1.4"
    }
}

workflow HPVDeepSeekTertiaryAnalysis {
    input {
        String output_basename
        File tumor_bam
        File tumor_bai
        File integration_bam
        File integration_bai
        File high_risk_snps_hpv
        File reference
        File hpv16_sublineages
        File hpv_status
    }

    call DetectHPVIntegrationBreakpoints {
        input:
            bam = integration_bam,
            bai = integration_bai,
            output_basename = output_basename
    }

    call Sublineages {
        input:
            bam = tumor_bam,
            bai = tumor_bai,
            reference = reference,
            hpv16_sublineages = hpv16_sublineages,
            hpv_status = hpv_status,
            output_basename = output_basename
    }

    call SublineagesDrawTree {
        input:
            phylogenetic_tree = Sublineages.phylogenetic_tree,
            sublineage_call_in = Sublineages.sublineage_call,
            output_basename = output_basename
    }

    call HPVHighRiskSNPs {
        input:
            bam = tumor_bam,
            bai = tumor_bai,
            high_risk_snps_hpv = high_risk_snps_hpv,
            reference = reference,
            output_basename = output_basename
    }

    output {
        File analysis_log = DetectHPVIntegrationBreakpoints.analysis_log
        File breakpoints = DetectHPVIntegrationBreakpoints.breakpoints
        File detailed_integration_summary = DetectHPVIntegrationBreakpoints.detailed_integration_summary
        File integration_breakpoints = DetectHPVIntegrationBreakpoints.integration_breakpoints
        File integration_summary = DetectHPVIntegrationBreakpoints.integration_summary
        File multiple_sequence_alignment = Sublineages.multiple_sequence_alignment
        File phylip_formatted_msa = Sublineages.phylip_formatted_msa
        File phylogenetic_tree_stats = Sublineages.phylogenetic_tree_stats
        File phylogenetic_tree = Sublineages.phylogenetic_tree
        File phylogenetic_tree_visualization = SublineagesDrawTree.phylogenetic_tree_visualization
        File sublineage_call = SublineagesDrawTree.sublineage_call
        File high_risk_snps_found = HPVHighRiskSNPs.high_risk_snps_found
    }
}
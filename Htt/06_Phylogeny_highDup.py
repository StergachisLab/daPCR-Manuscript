""" Identify sub-clusters of duplicates within large duplicate group(s) to track PCR errors accross PCR cycles. """

import pysam
import pandas as pd
import numpy as np
from skbio import TreeNode
import statistics as st
from glob import glob


min_counts = 1 # required var counts in phylo group
phylo_nDups = 3


# 1) Identify PCR errors -----------------------------------------------
counts_df_consensus_Humanized = pd.read_csv('htt_repeat_counts_Consensus_Humanized.tsv', sep='\t')
dev_df_humanized = pd.read_csv('group_bp_deviations_humanized.tsv', sep='\t')

# Filter out consensus reads with high PCR error rates (putative incorrect pbmarkdup groupings)
human_filt_cons = []
with open("duplicate_groups_to_filter.txt") as fr:
    for line in fr:
        human_filt_cons.append(line.strip())

counts_df_consensus_Humanized = counts_df_consensus_Humanized[~counts_df_consensus_Humanized['zmw'].isin(human_filt_cons)]
dev_df_humanized = dev_df_humanized[~dev_df_humanized['consensus_name'].isin(human_filt_cons)]
sample_names = sorted(counts_df_consensus_Humanized['sample'].unique())
strands = ['top','bottom']
phylo_groups = counts_df_consensus_Humanized[counts_df_consensus_Humanized['nDups'] >= phylo_nDups]

# Create read dict of phylo read groups
phylo_seq_groups = dict()
raw_read_seqs = dict()
for i in range(len(phylo_groups)):
    group_zmw_consensus = phylo_groups.iloc[i]['zmw']
    group_raw_zmw = dev_df_humanized[dev_df_humanized['consensus_name'] == group_zmw_consensus]['raw_zmw'].to_list()
    phylo_seq_groups[group_zmw_consensus] = {'raw_reads':group_raw_zmw, 'basecalls':{}}
    for raw_zmw in group_raw_zmw:
        raw_read_seqs[raw_zmw] = dict() # dict of per-read non-ref basecalls

# Identify RAW Read per-read non-ref basecalls from each sample and strand
for strand in strands:
    for sname in sample_names:
        raw_bam = f'data/{sname}/{sname}_daPCR.mm10.q111.fa_aligned_{strand.upper()}.bam'
        if len(phylo_groups[(phylo_groups['strand'] == strand) & (phylo_groups['sample'] == sname)]) > 0:
            py_aln = pysam.AlignmentFile(raw_bam, "rb")
            for read in py_aln.fetch('htt.exp', 500, 3831):
                if read.qname in raw_read_seqs.keys():
                    seq = read.seq
                    pair = read.get_aligned_pairs(matches_only=True, with_seq=True)
                    for pos in pair:
                        mcoord = pos[0]
                        ref_coord = pos[1] + 1
                        ref_base = pos[2].upper()
                        if seq[mcoord] != ref_base:
                            raw_read_seqs[read.qname][ref_coord] = seq[mcoord]
            py_aln.close()

# Identify CONSENSUS Read per-read non-ref basecalls from each sample and strand (to filter raw read calls against)
for strand in strands:
    for sname in sample_names:
        consensus_bam = f'data/{sname}/{sname}_pbdup_{strand.upper()}.consensus_aligned.bam'
        if len(phylo_groups[(phylo_groups['strand'] == strand) & (phylo_groups['sample'] == sname)]) > 0:
            py_aln = pysam.AlignmentFile(consensus_bam, "rb")
            for read in py_aln.fetch('htt.exp', 500, 3831):
                if read.qname in phylo_seq_groups.keys():
                    seq = read.seq
                    pair = read.get_aligned_pairs(matches_only=True, with_seq=True)
                    for pos in pair:
                        mcoord = pos[0]
                        ref_coord = pos[1] + 1
                        ref_base = pos[2].upper()
                        if seq[mcoord] != ref_base:
                            phylo_seq_groups[read.qname]['basecalls'][ref_coord] = seq[mcoord]
            py_aln.close()


# Create DF of non-consensus-read basecalls (can't be at same position as likely deamination) by raw reads per group ----------------------------------------------
df_list = []
for cons_zmw,v in phylo_seq_groups.items():
    group_consensus_basecalls = v['basecalls']
    raw_group_zmws = v['raw_reads']
    # Count PCR errors to enable filtering
    group_counts = dict()
    for raw_z in raw_group_zmws:
        for var_pos,var_base in raw_read_seqs[raw_z].items():
            if var_pos not in group_consensus_basecalls.keys():
                var_code = f'{var_pos}:{var_base}'
                if var_code not in group_counts.keys():
                    group_counts[var_code] = 1
                else:
                    group_counts[var_code] += 1
    filtered_var_pos = dict()
    for gc_var,gc_num in group_counts.items():
        gc_pos,gc_base = gc_var.split(':')
        gc_pos = int(gc_pos)
        if gc_num >= min_counts:
            filtered_var_pos[gc_pos] = gc_base
    # zmw by base vars
    df_rows = []
    df_cols = sorted(filtered_var_pos.keys())
    for read in raw_group_zmws:
        read_calls = [0 for p in df_cols]
        for i in range(len(df_cols)):
            if int(df_cols[i]) in raw_read_seqs[read]:
                read_calls[i] = 1
            df_rows.append([cons_zmw, read, df_cols[i], read_calls[i]])
    # Convert DF to long
    df = pd.DataFrame(df_rows, columns=['consensus_read','raw_zmw','position','mutation'])
    df_list.append(df)

joint_df = pd.concat(df_list, ignore_index=True)
joint_df['sample'] = joint_df['consensus_read'].map(phylo_groups.set_index('zmw')['sample'])


# Filter out errors within the repeat (often alignment artifacts)
padding = 10 # include padding on either side of the repeat to account for alignment issues
rep_start = 2170
rep_end = 2508
joint_df = joint_df[(joint_df['position'] < rep_start-padding) | (joint_df['position'] > rep_end+padding)]

# Filter out error within X bp of each end of the region
min_dist = 60
rStart = 500
rEnd = 3831
joint_df = joint_df[(joint_df['position'] > (rStart+min_dist)) & (joint_df['position'] < (rEnd-min_dist))]


# dups and errors per group
mut_dup_df = pd.DataFrame(joint_df['consensus_read'].value_counts())
mut_dup_df = mut_dup_df.reset_index()

nDup_rep_lookup = phylo_groups.set_index('zmw')['nDups'].to_dict()
sample_rep_lookup = phylo_groups.set_index('zmw')['sample'].to_dict()
strand_rep_lookup = phylo_groups.set_index('zmw')['strand'].to_dict()

mut_dup_df['nDups'] = mut_dup_df['consensus_read'].map(nDup_rep_lookup)
mut_dup_df['nMut'] = mut_dup_df['count'] / mut_dup_df['nDups']
mut_dup_df['sample'] = mut_dup_df['consensus_read'].map(sample_rep_lookup)
mut_dup_df['strand'] = mut_dup_df['consensus_read'].map(strand_rep_lookup)

# WRITE DFs
joint_df.to_csv('phylogeny_HTT_batch2_perError_JointDF.csv', index = False)
mut_dup_df.to_csv('phylogeny_HTT_batch2_ConsensusSummary_DF.csv', index = False)


# Generate Trees ---------------------------------------------------------
# if a raw read matches consensus (all 0s, no errors) count as a distance of 0

def build_ancestral_tree(df, root_name):
    # Convert to numpy array
    X = df.to_numpy(dtype=int)
    names = df.index.astype(str).tolist()
    # Check that values are binary
    if not np.isin(X, [0, 1]).all():
        raise ValueError("Dataframe must contain only 0/1 values.")
    # Find root
    if root_name not in df.index:
        raise ValueError(f"{root_name} not found in dataframe.")
    root_idx = names.index(root_name)
    states = {name: X[i] for i, name in enumerate(names)} # Dictionary of sequences
    nodes = {root_name: TreeNode(name=root_name)} # Start root
    # Sort by number of mutations
    # This guarantees potential ancestors are considered first.
    ordered_names = sorted(names, key=lambda n: states[n].sum())
    # Make sure root is first
    ordered_names.remove(root_name)
    ordered_names.insert(0, root_name)
    for name in ordered_names:
        if name == root_name:
            continue
        child_state = states[name]
        # Candidate ancestors:
        # all mutations in ancestor must occur in child
        candidates = []
        for ancestor in ordered_names:
            if ancestor == name:
                continue
            ancestor_state = states[ancestor]
            # ancestor mutations ⊆ child mutations
            if np.all(ancestor_state <= child_state):
                # Strict subset
                if np.any(ancestor_state < child_state):
                    candidates.append(ancestor)
        if not candidates:
            raise ValueError(f"No ancestral parent found for {name}")
        # Choose the most derived candidate, i.e. the candidate with the largest number of mutations.
        parent = max(candidates, key=lambda x: states[x].sum())
        nodes[name] = TreeNode(name=name) # Create node
        nodes[parent].append(nodes[name]) # Attach to parent
    return(nodes[root_name])

def node_depths(tree):
    depths = {}
    def traverse(node, depth):
        depths[node] = depth
        for child in node.children:
            traverse(child, depth + 1)
    traverse(tree.root(), 0)
    return(depths)

# Add tree structure to dataframe
tree_calls_df = joint_df[['consensus_read','raw_zmw','sample']].drop_duplicates()
tree_calls_df['tree_depth'] = None
tree_calls_df['node_parent'] = None
tree_calls_df['unique_node'] = -1

# Counter for unique tree nodes (across all trees)
node_num = 1
overall_samples_to_group = dict()
for cons_name in tree_calls_df['consensus_read'].unique():
    group_df = joint_df[joint_df['consensus_read'] == cons_name]
    group_pos = sorted(group_df['position'].unique())
    group_dict = {z:{gp:0 for gp in group_pos} for z in group_df['raw_zmw'].unique()}
    for i in range(len(group_df)):
        row = group_df.iloc[i,]
        z = row['raw_zmw']
        p = row['position']
        m = row['mutation']
        group_dict[z][p] = m
    # ADD CONSENSUS as all 0s to the group for the tree generation
    group_dict[cons_name] = {gp:0 for gp in group_pos}
    group_calls_df = pd.DataFrame.from_dict(group_dict, orient="index")
    # Keep the Consensus read
    group_calls_df["_keep"] = group_calls_df.index == cons_name
    group_calls_df_unique = (group_calls_df.sort_values("_keep", ascending=False).drop(columns="_keep").drop_duplicates())
    group_calls_df = group_calls_df.drop(columns='_keep')
    # Group identical sequences
    groups = group_calls_df.groupby(list(group_calls_df), sort=False).groups
    sample_to_group = {}
    for seq, samples in groups.items():
        for sample in samples:
            sample_to_group[sample] = list(samples)
            overall_samples_to_group[sample] = list(samples) # for downstream tracking of identical node reads
    rooted = build_ancestral_tree(group_calls_df_unique, cons_name)
    n_depths = node_depths(rooted)
    group_calls_df = group_calls_df.drop(cons_name) # Drop consensus read
    group_calls_df['depth'] = None
    for node,depth in n_depths.items():
        for samp in sample_to_group[node.name]:
            group_calls_df.loc[group_calls_df.index == samp, 'depth'] = depth
            tree_calls_df.loc[tree_calls_df['raw_zmw'] == samp, 'tree_depth'] = depth
            if node.parent:
                node_parent = node.parent.name
            else:
                node_parent = None
            tree_calls_df.loc[tree_calls_df['raw_zmw'] == samp, 'node_parent'] = node_parent
            tree_calls_df.loc[tree_calls_df['raw_zmw'] == samp, 'unique_node'] = node_num
        node_num += 1


# Add HTT Repeat lengths ----------------------------------------------
cons_repeat_df = pd.read_csv("htt_repeat_counts_Consensus_Humanized.tsv", sep = "\t")
raw_repeat_df = pd.read_csv("htt_repeat_counts_RawReads_Humanized.tsv", sep = "\t")

raw_repeat_dict = raw_repeat_df.set_index("zmw")["repeat_bp"].to_dict()
cons_repeat_dict = cons_repeat_df.set_index("zmw")["repeat_bp"].to_dict()
merged_repeat_dict = raw_repeat_dict | cons_repeat_dict

tree_calls_df['parent_repeat_bp'] = tree_calls_df['node_parent'].map(merged_repeat_dict)
tree_calls_df['raw_repeat_bp'] = tree_calls_df['raw_zmw'].map(merged_repeat_dict)
tree_calls_df['consensus_repeat_bp'] = tree_calls_df['consensus_read'].map(merged_repeat_dict)


# Level 1 will use the consensus bp. Lower levels will use an average of parent reads (identical error profile, contained in the same parent node)
raw_parent_bp_mean = dict()
raw_parent_nReads = dict()
for row in tree_calls_df.iterrows():
    if row[1]['tree_depth'] > 1:
        bp_lengths = []
        for raw in overall_samples_to_group[row[1]['node_parent']]:
            bp_lengths.append(merged_repeat_dict[raw])
        raw_parent_bp_mean[row[1]['raw_zmw']] = st.mean(bp_lengths)
        raw_parent_nReads[row[1]['raw_zmw']] = len(bp_lengths)
    else:
        raw_parent_bp_mean[row[1]['raw_zmw']] = row[1]['consensus_repeat_bp']
        raw_parent_nReads[row[1]['raw_zmw']] = 1

tree_calls_df['parent_nodes_mean_bp'] = tree_calls_df['raw_zmw'].map(raw_parent_bp_mean)
tree_calls_df['parent_nodes_nReads'] = tree_calls_df['raw_zmw'].map(raw_parent_nReads)
tree_calls_df['bp_diff_from_parent'] = tree_calls_df['raw_repeat_bp'] - tree_calls_df['parent_nodes_mean_bp']


# Add parent unique node when possible
tree_calls_df['unique_parent_node'] = None
for row in tree_calls_df.iterrows():
    par_name = row[1]['node_parent']
    if par_name != None:
        if row[1]['tree_depth'] == 1:
            subset = tree_calls_df.loc[(tree_calls_df['consensus_read'] == par_name) & (tree_calls_df['tree_depth'] == 0), 'unique_node']
        elif row[1]['tree_depth'] > 1:
            subset = tree_calls_df.loc[tree_calls_df['raw_zmw'] == par_name, 'unique_node']
        if len(subset) > 0:
            uniq_par_node = subset.values[0]
            tree_calls_df.loc[tree_calls_df['raw_zmw'] == row[1]['raw_zmw'], 'unique_parent_node'] = uniq_par_node


# Write Tree Calls
tree_calls_df.to_csv('phylogeny_HTT_batch2_TreeCalls_DF.csv', index = False)


# Output BAM with tag of Consensus read -------------------------------------------
new_bam = "HTT_expt6_daPCR.phylo_labels.bam"

TOP = sorted(glob('data/*/HTT_*_daPCR.mm10.q111.fa_aligned_TOP.bam'))
BOTTOM = sorted(glob('data/*/HTT_*_daPCR.mm10.q111.fa_aligned_BOTTOM.bam'))
TOP_CONS = sorted(glob('data/*/HTT_*_pbdup_TOP.consensus_aligned.bam'))
BOTTOM_CONS = sorted(glob('data/*/HTT_*_pbdup_BOTTOM.consensus_aligned.bam'))

raw_to_cons_dict = dict(zip(tree_calls_df["raw_zmw"], tree_calls_df["consensus_read"]))
unique_node_dict = dict(zip(tree_calls_df["raw_zmw"], tree_calls_df["unique_node"]))
tree_depth_dict = dict(zip(tree_calls_df["raw_zmw"], tree_calls_df["tree_depth"]))
unique_node_Cons_dict = dict(zip(tree_calls_df["consensus_read"], tree_calls_df["tree_depth"]))

# Create new BAM
top_bam = pysam.AlignmentFile(TOP[0], "rb")
labeled_bam = pysam.AlignmentFile(new_bam, "wb", template=top_bam)

# Add RAW reads to BAM
for i in range(len(TOP)):
    top_bam = pysam.AlignmentFile(TOP[i], "rb")
    bottom_bam = pysam.AlignmentFile(BOTTOM[i], "rb")
    top_cons_bam = pysam.AlignmentFile(TOP_CONS[i], "rb")
    bottom_cons_bam = pysam.AlignmentFile(BOTTOM_CONS[i], "rb")
    for read in top_bam:
        if read.qname in raw_to_cons_dict.keys():
            read.set_tag('cr', raw_to_cons_dict[read.qname])
            read.set_tag('st', 'CT')
            read.set_tag('un', unique_node_dict[read.qname])
            read.set_tag('td', tree_depth_dict[read.qname])
            labeled_bam.write(read)
    for read in bottom_bam:
        if read.qname in raw_to_cons_dict.keys():
            read.set_tag('cr', raw_to_cons_dict[read.qname])
            read.set_tag('st', 'GA')
            read.set_tag('un', unique_node_dict[read.qname])
            read.set_tag('td', tree_depth_dict[read.qname])
            labeled_bam.write(read)
    # Add consensus reads to BAM
    for read in top_cons_bam:
        if read.qname in raw_to_cons_dict.values():
            read.set_tag('cr', "Consensus")
            read.set_tag('st', 'CT')
            read.set_tag('un', unique_node_Cons_dict[read.qname])
            read.set_tag('td', 0)
            labeled_bam.write(read)
    for read in bottom_cons_bam:
        if read.qname in raw_to_cons_dict.values():
            read.set_tag('cr', "Consensus")
            read.set_tag('st', 'GA')
            read.set_tag('un', unique_node_Cons_dict[read.qname])
            read.set_tag('td', 0)
            labeled_bam.write(read)
    top_bam.close()
    bottom_bam.close()
    top_cons_bam.close()
    bottom_cons_bam.close()
labeled_bam.close()


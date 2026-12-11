# Calculate quartet concordance factors from the study gene trees for SNaQ.
using PhyloNetworks  # Load PhyloNetworks.

gene_tree_file = get(ARGS, 1, "all.treefile")
isfile(gene_tree_file) || error("Gene tree file not found: $gene_tree_file")
genetrees = readMultiTopology(gene_tree_file)  # Read the gene trees.
q,t = countquartetsintrees(genetrees)  # Count quartet topologies across loci.
df = writeTableCF(q,t)  # Create the quartet concordance factor table.

using CSV  # Load the CSV writer.
CSV.write("tableCF.csv", df)  # Save the table for SNaQ.
raxmlCF = readTableCF("tableCF.csv")  # Read the saved quartet table.

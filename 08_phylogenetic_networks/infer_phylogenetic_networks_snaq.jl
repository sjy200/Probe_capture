using Distributed

species_tree_file = get(ARGS, 1, "ASTRAL-pro3.treefile")
isfile(species_tree_file) || error("ASTRAL starting tree not found: $species_tree_file")

addprocs(14)  # Start 14 Julia workers.

@everywhere using PhyloNetworks

# 1. Read the concordance factor table and starting tree.
raxmlCF = readTableCF("tableCF.csv")
speciestree = readTopology(species_tree_file)
outgroup_taxa = ["Ovalipes_punctatus.ORP", "Liagore_rubromaculata.ORP"]
missing_outgroups = setdiff(outgroup_taxa, tipLabels(speciestree))
isempty(missing_outgroups) || error("Starting tree is missing outgroup taxa: $(join(missing_outgroups, ", "))")

# SNaQ accepts one rooting label for output; use the original Ovalipes label.
rooting_taxon = first(outgroup_taxa)

# 2. Estimate networks with h from 0 to 5.
max_h = 5
nets = Vector{HybridNetwork}(undef, max_h + 1)

println("Starting h=0...")
nets[1] = snaq!(speciestree, raxmlCF, hmax=0, filename="net0", 
                outgroup=rooting_taxon, seed=123, runs=15)

for h in 1:max_h
    println("Starting h=$h...")
    # Start the next search from the preceding network.
    nets[h+1] = snaq!(nets[h], raxmlCF, hmax=h, filename="net$h", 
                      outgroup=rooting_taxon, seed=123+10*h, runs=15)
end

# 3. Export the scores for comparison across h values.
scores = [n.loglik for n in nets]
open("loglik_scores.txt", "w") do f
    for (h, s) in enumerate(scores)
        write(f, "h=$(h-1): $s\n")
    end
end

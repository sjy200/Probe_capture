import sys
import os
from itertools import combinations
from ete3 import Tree
from multiprocessing import Pool, cpu_count

def generate_species_combinations(species_line, fixed_element="Danio_rerio"):
    """
    Generate taxon combinations for each species list.
    Each combination contains three ingroup taxa and the fixed outgroup.
    """
    species_list = [s.strip() for s in species_line.split(",") if s.strip()]
    if len(species_list) < 3:
        print(f"Warning: Line has less than 3 species: {species_line}")
        return []
    return [list(combo) + [fixed_element] for combo in combinations(species_list, 3)]

def process_combo_trees(trees, combo, outgroup):
    """
    Prune all input trees to one taxon combination and return the results.
    """
    results = []
    for newick_tree in trees:
        try:
            tree = Tree(newick_tree.strip(), format=1)
            tree.prune(combo, preserve_branch_length=True)
            tree.set_outgroup(outgroup)
            results.append(tree.write(format=2))
        except Exception as e:
            print(f"Error processing tree: {newick_tree}\n{e}")
    return combo, results

def process_line_trees(trees, species_line, outgroup, num_processes, output_folder):
    """
    Process all taxon combinations for one species-list line.
    """
    species_combinations = generate_species_combinations(species_line, outgroup)
    if not species_combinations:
        return

    with Pool(processes=num_processes) as pool:
        tasks = [(trees, combo, outgroup) for combo in species_combinations]
        results = pool.starmap(process_combo_trees, tasks)

        for combo, combo_trees in results:
            combo_name = "_".join(sorted(combo))  # Name the output after the sorted taxon combination.
            output_file = os.path.join(output_folder, f"{combo_name}.newick")
            with open(output_file, "w") as outfile:
                for tree in combo_trees:
                    if tree:
                        outfile.write(tree + "\n")

if __name__ == "__main__":
    if len(sys.argv) != 5:
        print("Usage: python3 prune_gene_trees_for_quibl.py <species_groups> <gene_trees> <output_folder> <outgroup>")
        sys.exit(1)

    input_file_a = sys.argv[1]  # Species groups, one per line.
    input_file_b = sys.argv[2]  # Input Newick gene trees.
    output_folder = sys.argv[3]  # Output directory.
    fixed_element_and_outgroup = sys.argv[4]  # Fixed taxon and rooting outgroup.

    # Create the output directory if needed.
    os.makedirs(output_folder, exist_ok=True)

    # Read each species-group line independently.
    with open(input_file_a, "r") as infile:
        species_lines = [line.strip() for line in infile if line.strip()]

    # Read the input gene trees.
    with open(input_file_b, "r") as infile:
        trees = infile.readlines()

    if not trees:
        print("Error: No trees found in the tree file!")
        sys.exit(1)

    # Process each species group in parallel.
    num_processes = cpu_count()
    for species_line in species_lines:
        print(f"Processing species line: {species_line[:50]}...")  # Limit the displayed species list to 50 characters.
        process_line_trees(trees, species_line, fixed_element_and_outgroup,
                          num_processes, output_folder)

import random
import os
from multiprocessing import Pool, cpu_count

def process_repeat(args):
    repeat, tree_file, total_trees, num_trees, cwd, output_base_dir, outgroup = args

    # Sample distinct line indices.
    random_lines = random.sample(range(total_trees), num_trees)
    random_lines.sort()

    # Prepare the output file paths.
    output_tree_file = os.path.join(output_base_dir, f"input_trees_{repeat}.tree")
    config_file = os.path.join(output_base_dir, f"config_{repeat}.cfg")
    script_file = os.path.join(output_base_dir, f"bootstrap_{repeat}.sh")

    # Read the input gene trees.
    with open(tree_file, "r") as f:
        trees = f.readlines()

    # Write the selected trees in input order.
    selected_trees = [trees[line].strip() for line in random_lines]
    with open(output_tree_file, "w") as tf:
        tf.write("\n".join(selected_trees))

    # Write the QuIBL configuration.
    config_content = f"""[Input]
treefile: {os.path.join(cwd, output_tree_file)}
numdistributions: 2
likelihoodthresh: 0.01
numsteps: 50
gradascentscalar: 0.5
totaloutgroup: {outgroup}
multiproc: True
maxcores: 10

[Output]
OutputPath: {os.path.join(cwd, output_base_dir)}/out_{repeat}.csv
"""
    with open(config_file, "w") as cfg:
        cfg.write(config_content)

    # Write the shell job script.
    script_content = f"""#!/bin/bash
# Run with the QuIBL environment already active.

"${{QUIBL_PYTHON:-python}}" "${{QUIBL_PY:-QuIBL.py}}" "{os.path.join(cwd, config_file)}" > "{os.path.join(cwd, output_base_dir)}/out_{repeat}.log" 2>&1
"""
    with open(script_file, "w") as sf:
        sf.write(script_content)
    os.chmod(script_file, 0o755)  # Make the generated job executable.

    return repeat

def process_single_tree(tree_file, output_base_dir, outgroup):
    cwd = os.getcwd()

    # Prepare the paths for a full-tree run.
    config_file = os.path.join(output_base_dir, "config.cfg")
    script_file = os.path.join(output_base_dir, "bootstrap.sh")

    # Write the full-tree QuIBL configuration.
    config_content = f"""[Input]
treefile: {os.path.join(cwd, tree_file)}
numdistributions: 2
likelihoodthresh: 0.01
numsteps: 50
gradascentscalar: 0.5
totaloutgroup: {outgroup}
multiproc: True
maxcores: 10

[Output]
OutputPath: {os.path.join(cwd, output_base_dir)}/out.csv
"""
    with open(config_file, "w") as cfg:
        cfg.write(config_content)

    # Write the shell job script.
    script_content = f"""#!/bin/bash
# Run with the QuIBL environment already active.

"${{QUIBL_PYTHON:-python}}" "${{QUIBL_PY:-QuIBL.py}}" "{os.path.join(cwd, config_file)}" > "{os.path.join(cwd, output_base_dir)}/out.log" 2>&1
"""
    with open(script_file, "w") as sf:
        sf.write(script_content)
    os.chmod(script_file, 0o755)  # Make the generated job executable.

    print(f"Config and script generated for {tree_file} (no bootstrap).")

def main(input_dir, outgroup):
    # Set sampling parameters and paths.
    cwd = os.getcwd()
    num_trees = 800  # Number of trees per subset.
    num_repeats = 100  # Number of subsampling repetitions.
    bootstrap_threshold = 3000  # Only subsample inputs with more than this many lines.

    # Find .newick inputs in the input directory.
    tree_files = [os.path.join(input_dir, f) for f in os.listdir(input_dir) if f.endswith(".newick")]
    if not tree_files:
        print(f"No tree files found in {input_dir}")
        return

    # Use a separate output directory for each tree set.
    for tree_file in tree_files:
        file_name = os.path.splitext(os.path.basename(tree_file))[0]
        output_base_dir = os.path.join("bootstrap_repeats", file_name)
        os.makedirs(output_base_dir, exist_ok=True)

        # Count the lines in the tree file.
        with open(tree_file, "r") as f:
            total_trees = len(f.readlines())

        # Choose between subsampling and a full-tree run.
        if total_trees > bootstrap_threshold:
            print(f"Processing {tree_file} with bootstrap (total trees: {total_trees})...")
            # Prepare repeated jobs in parallel.
            with Pool(processes=cpu_count()) as pool:
                args = [(repeat, tree_file, total_trees, num_trees, cwd, output_base_dir, outgroup) for repeat in range(1, num_repeats + 1)]
                for result in pool.imap_unordered(process_repeat, args):
                    print(f"File: {file_name}, Repeat {result} completed.")
        else:
            print(f"Processing {tree_file} without bootstrap (total trees: {total_trees})...")
            process_single_tree(tree_file, output_base_dir, outgroup)

    print("All tree files processed.")

if __name__ == "__main__":
    import sys

    # Validate command-line arguments.
    if len(sys.argv) != 3:
        print("Usage: python3 prepare_quibl_subsampling_jobs.py <input_tree_directory> <outgroup>")
        sys.exit(1)

    input_dir = sys.argv[1]
    outgroup = sys.argv[2]
    main(input_dir, outgroup)
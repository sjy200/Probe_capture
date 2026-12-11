import os
import subprocess
import shutil

# ============================================================
# 1. Configure input and output paths.
# ============================================================

# Use a bgzip-compressed, indexed input VCF.
VCF_INPUT = os.environ.get("FILTERED_VCF", "final_filtered.vcf.gz")
# Set the directory containing region BED files.
BASE_DIR = os.environ.get("REGION_BED_DIR", "regions25")

# Resolve the BED paths below.
BED_FILES = {
    "cds": os.path.join(BASE_DIR, "exon.sorted.bed"),
    "introns": os.path.join(BASE_DIR, "intron.sorted.bed"),
    "4D_sites": os.path.join(BASE_DIR, "4d.sorted.bed"),
    "non4d": os.path.join(BASE_DIR, "non4d.sorted.bed"),
    "supercontigs": os.environ.get("CALLABLE_BED", "callable_regions.bed")
}
# Example of configuring a single region.
# BED_FILES = {
#     "supercontigs": "callable_regions.bed"
# }

# Output directory
OUTPUT_DIR = "./extracted_vcf_results"

# Set an explicit bcftools executable path if needed.
BCFTOOLS_PATH = os.environ.get("BCFTOOLS", "bcftools")

# ============================================================

def check_env():
    """Check dependencies and input files."""
    if not shutil.which(BCFTOOLS_PATH):
        print(f"ERROR: Cannot find {BCFTOOLS_PATH}.")
        print("Install bcftools with Conda or load its module.")
        return False
    
    if not os.path.exists(VCF_INPUT):
        print(f"ERROR: Input VCF not found: {VCF_INPUT}")
        return False
    
    # Look for a tabix or CSI index.
    if not (os.path.exists(VCF_INPUT + ".tbi") or os.path.exists(VCF_INPUT + ".csi")):
        print(f"WARNING: No VCF index found. Attempting to create one.")
        try:
            subprocess.run([BCFTOOLS_PATH, "index", VCF_INPUT], check=True)
        except Exception as e:
            print(f"Could not index the VCF: {e}")
            return False
            
    if not os.path.exists(OUTPUT_DIR):
        os.makedirs(OUTPUT_DIR)
        
    return True

def run_extraction():
    """Extract VCF records by region."""
    if not check_env():
        return

    for key, bed_file in BED_FILES.items():
        if not os.path.exists(bed_file):
            print(f"Skipping {key}: BED file not found: {bed_file}")
            continue

        output_vcf = os.path.join(OUTPUT_DIR, f"target_{key}.vcf")
        print(f"Extracting {key} to {output_vcf}.")

        # Build the bcftools command.
        # Use -R to select regions from the BED file.
        # Use -O v for uncompressed VCF; -O z selects compressed VCF.
        cmd = [
            BCFTOOLS_PATH, "view",
            "-R", bed_file,
            VCF_INPUT,
            "-O", "v",
            "-o", output_vcf
        ]

        try:
            result = subprocess.run(cmd, capture_output=True, text=True, check=True)
            print(f"Finished extracting {key}.")
        except subprocess.CalledProcessError as e:
            print(f"Error while extracting {key}.")
            print(f"bcftools error: {e.stderr}")

    print("\nExtraction complete. Output directory:", os.path.abspath(OUTPUT_DIR))

if __name__ == "__main__":
    run_extraction()

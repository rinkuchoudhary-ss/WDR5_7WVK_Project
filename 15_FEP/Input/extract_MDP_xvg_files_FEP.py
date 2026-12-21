import os
import shutil

# Define base directory and destination folder
base_dir = os.getcwd()  # or specify path like "/path/to/lambdas"
dest_dir = os.path.join(base_dir, "collected_mdps")

# Create destination directory if it doesn't exist
os.makedirs(dest_dir, exist_ok=True)

# Loop over Lambda0 to Lambda20
for i in range(21):
    lambda_folder = f"Lambda_{i}"
    production_md_folder = os.path.join(base_dir, lambda_folder, "Production_MD")
    mdp_file = f"md{i}.xvg"
    mdp_path = os.path.join(production_md_folder, mdp_file)

    if os.path.isfile(mdp_path):
        dest_path = os.path.join(dest_dir, mdp_file)
        shutil.copy2(mdp_path, dest_path)
        print(f"Copied: {mdp_path} -> {dest_path}")
    else:
        print(f"File not found: {mdp_path}")

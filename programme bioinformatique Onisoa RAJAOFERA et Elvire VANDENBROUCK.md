# Bioinformatics project : CY Antibio-Tech
# by Onisoa RAJAOFERA and Elvire VANDENBROUCK



# Library call to simplify
import math
import matplotlib.pyplot as plt
import shutil
from pathlib import Path



# Configuration and constants

path = Path(__file__).parent
input_file = path / "input"
output_file = path / "output"
images_file = path / "images"
COLORS = {"Placebo": "blue", "Antibiotic": "red"}
# Indicates if the first row of the CSV file contains column names
skip_first_line = False  

# Data extractions and processing functions

#Reading the CSV file and returning a list of cleaned rows
def read_csv_lines(file_path, skip_header=False): 
    # Empty list that will contains lines processed
    rows = []  
    with open(file_path, "r", encoding="utf-8") as f:
        lines = f.readlines()[1:] if skip_header else f.readlines()
        for line in lines:
            clean_line = line.strip()
            if clean_line:
                rows.append([col.strip() for col in clean_line.split(";")])
    return rows

# Creates the “input,” “output,” and “images” folders, then copies the data file to the “input” folder
def setup_folders(source_file):
    
    name = source_file.stem  # Retrieve the file name without its extension
    out_file = output_file / name
    img_file = images_file / name
    # Still working if the files already exist 
    for folder in (input_file, out_file, img_file):
        folder.mkdir(parents=True, exist_ok=True)   
    destination = input_file / source_file.name
    # Prevents a file from being copied to itself
    if source_file.resolve() != destination.resolve():   
        shutil.copy(source_file, destination)
    return out_file, img_file

# Extracts the maximum and minimum values of sample site and treatment
def extract_daily_values(rows, sample_site, treatment): 

    group = {}
    for data in rows:
        if data[2] == treatment and data[8].lower() == sample_site.lower():
            day = int(data[5])
            val = float(data[9].replace(",", "."))
            if val > 0:
                group.setdefault(day, []).append(math.log10(val))

    # For each day we calculate the minimum, the maximum, and the average values of live bacterias
    days = sorted(group.keys())
    y_min = [min(group[d]) for d in days]
    y_max = [max(group[d]) for d in days]
    y_mean = [sum(group[d]) / len(group[d]) for d in days]

    return days, y_min, y_max, y_mean

# Saves the data in the folders
def save_daily_values(stats, out_file, filename):
    
    days, y_min, y_max, y_mean = stats
    with open(out_file / filename, "w", encoding="utf-8") as f:
        f.write("day;log10_min;log10_max;log10_mean\n")
        for row in zip(days, y_min, y_max, y_mean):
            f.write(";".join(str(v) for v in row) + "\n")

# Extracts sample site and treatment values from each line
def extract_values(rows, sample_site, treatment): 

    values = []
    for data in rows:
        if data[2] == treatment and data[8].lower() == sample_site.lower():
            val = float(data[9].replace(",", "."))
            if val > 0:
                values.append(math.log10(val))
    return values

# Sort the data into two categories : placebo or antibiotic

def save_values(plb_values, abx_values,out_file, filename):
    
    with open(out_file / filename, "w", encoding="utf-8") as f:
        f.write("treatment;log10_value\n")
        for v in plb_values:
            f.write(f"Placebo;{v}\n")
        for v in abx_values:
            f.write(f"Antibiotic;{v}\n")



# Graphics functions

# Trace a curve for the colon
def graph_colon_evolution(abx_stats, plb_stats, img_file, filename):
    
    fig, ax = plt.subplots(figsize=(9, 5))

    series = [("Antibiotic", abx_stats, COLORS["Antibiotic"], "o"), ("Placebo", plb_stats, COLORS["Placebo"], "s"),]
    for label, (x, ymin, ymax, ymean), color, marker in series:
        ax.fill_between(x, ymin, ymax, color=color, alpha=0.2, label=f"{label} range (min-max)")
        ax.plot(x, ymean, color=color, linewidth=2, marker=marker, label=f"{label} mean")
    # Legends le graph
    ax.set_xlabel("Washout day")
    ax.set_ylabel("log10(live bacteria/wet g)")
    ax.set_title("Fecal live bacteria (colon): Antibiotic vs Placebo")
    ax.legend()
    ax.grid(True, linestyle="--", alpha=0.5)

    fig.tight_layout()
    fig.savefig(img_file/filename, dpi=200)
    plt.show()


 # Trace a comparative graph between the placebo and the antibiotic with individual data points
def graph_site_boxplot(plb_values, abx_values, title, img_file, filename):
   
    fig, ax = plt.subplots(figsize=(7, 5))

    box = ax.boxplot([plb_values, abx_values], positions=[1, 2], widths=0.2, patch_artist=True,)

    for patch, color in zip(box["boxes"], [COLORS["Placebo"], COLORS["Antibiotic"]]):
        patch.set_facecolor(color)
        patch.set_alpha(0.3)
        patch.set_edgecolor(color)

    for median in box["medians"]:
        median.set_color("black")

    ax.scatter([1] * len(plb_values), plb_values, color=COLORS["Placebo"], alpha=0.6, label="Placebo")
    ax.scatter([2] * len(abx_values), abx_values, color=COLORS["Antibiotic"], alpha=0.6, label="Antibiotic")
    # Legends le graph
    ax.set_xticks([1, 2])
    ax.set_xticklabels(["Placebo", "Antibiotic"])
    ax.set_xlabel("Treatment")
    ax.set_ylabel("log10(live bacteria/wet g)")
    ax.set_title(title)
    ax.legend()
    ax.grid(True, linestyle="--", alpha=0.5)

    fig.tight_layout()
    fig.savefig(img_file/filename, dpi=200)
    plt.show()



def process_file(csv_file):
    out_file, img_file = setup_folders(csv_file)
    rows = read_csv_lines(csv_file, skip_header=skip_first_line)

    # Extraction of data from the colon
    colon_abx = extract_daily_values(rows, "colon", "Antibiotic")
    colon_plb = extract_daily_values(rows, "colon", "Placebo")
    save_daily_values(colon_abx, out_file, "colon_antibiotic.csv")
    save_daily_values(colon_plb, out_file, "colon_placebo.csv")

    # Extraction of data from the cecum
    caecum_abx = extract_values(rows, "caecum", "Antibiotic")
    caecum_plb = extract_values(rows, "caecum", "Placebo")
    save_values(caecum_plb, caecum_abx, out_file, "caecum_values.csv")

    # Extraction of data from the ileum
    ileum_abx = extract_values(rows, "ileum", "Antibiotic")
    ileum_plb = extract_values(rows, "ileum", "Placebo")
    save_values(ileum_plb, ileum_abx, out_file, "ileum_values.csv")

    # Generating the graphs
    graph_colon_evolution(colon_abx, colon_plb, img_file, "fecal_live_bacteria.png")
    graph_site_boxplot(caecum_plb, caecum_abx, "Caecal live bacteria", img_file, "caecal_live_bacteria.png")
    graph_site_boxplot(ileum_plb, ileum_abx, "Ileal live bacteria", img_file, "ileal_live_bacteria.png")
    
    

# Main program

csv_files = sorted(path.glob("*.csv"))  

for csv_file in csv_files:  
    process_file(csv_file)

# End


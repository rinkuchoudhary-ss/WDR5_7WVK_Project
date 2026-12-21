from rdkit import Chem
from rdkit.Chem import Draw
from reportlab.lib.pagesizes import letter
from reportlab.lib import colors
from reportlab.lib.units import inch
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Image, Table, TableStyle
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
import shutil, os


def smiles_to_image(smiles, title=None):
    mol = Chem.MolFromSmiles(smiles)
    if mol is not None:
        img = Draw.MolToImage(mol, size=(400, 400), fitImage=True)
        if title:
            img.title = title
        return img
    else:
        return None


def save_images_to_pdf(images, titles, filename):
    doc = SimpleDocTemplate(filename, pagesize=letter)
    elements = []
    styles = getSampleStyleSheet()
    title_style = ParagraphStyle(name='Title', parent=styles['Title'], fontSize=14)
    image_width = 4 * inch
    image_height = 4 * inch

    # Creating a grid layout for images and titles
    grid = []
    for i, (img, title) in enumerate(zip(images, titles)):
        if img:
            img_path = f"output/{filename}_img_{i}.png"
            img.save(img_path)
            img_flowable = Image(img_path, width=image_width / 2, height=image_height / 2)
            title_paragraph = Paragraph(title, title_style)
            grid.append([img_flowable, title_paragraph])

    if not grid:
        print("No valid molecules to render — nothing was written to the PDF.")
        return

    # Create table with images and titles
    grid = [grid[i:i + 3] for i in range(0, len(grid), 3)]
    t = Table(grid, colWidths=[image_width / 1.5, image_width / 1.5], rowHeights=[image_height / 1.5 for _ in grid])
    t.setStyle(TableStyle([
        ('INNERGRID', (0, 0), (-1, -1), 1, colors.black),  # Add inner border
        ('BOX', (0, 0), (-1, -1), 1, colors.black),       # Add outer border
        ('VALIGN', (0, 0), (-1, -1), 'MIDDLE'),           # Vertical alignment
        ('ALIGN', (0, 0), (-1, -1), 'CENTER'),            # Horizontal alignment
    ]))

    elements.append(t)
    doc.build(elements)


def load_smiles_file(file_path):
    """Read a tab-separated file (SMILES<TAB>Title), skipping the header row.
    Skips blank lines and malformed rows instead of crashing."""
    smiles_list = []
    titles = []

    with open(file_path, "r", encoding="utf-8") as f:
        lines = f.readlines()

    if not lines:
        raise ValueError("Input file is empty.")

    # Skip header row
    for line_num, raw_line in enumerate(lines[1:], start=2):
        line = raw_line.strip()
        if not line:
            continue  # skip blank lines

        parts = line.split("\t")
        smi = parts[0].strip()

        if len(parts) >= 2 and parts[1].strip():
            title = parts[1].strip()
        else:
            # No title column present for this row — auto-generate one
            title = f"Compound {line_num}"
            print(f"Line {line_num}: no title found, using '{title}' -> {raw_line!r}")

        smiles_list.append(smi)
        titles.append(title)

    return smiles_list, titles


# Example usage:
if __name__ == "__main__":
    os.makedirs("output", exist_ok=True)

    # .strip() removes accidental leading/trailing spaces from pasted input;
    # .strip('"') removes quotes if the path was pasted via "Copy as path" on Windows
    file = input("Enter the file name: ").strip().strip('"')

    try:
        smiles_list, titles = load_smiles_file(file)

        images = []
        for smile in smiles_list:
            img = smiles_to_image(smile)
            images.append(img)

        save_images_to_pdf(images, titles, "output.pdf")
    except Exception as e:
        print(e)
    finally:
        shutil.rmtree("output", ignore_errors=True)
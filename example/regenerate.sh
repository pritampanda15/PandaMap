#!/usr/bin/env bash
# Regenerate every file under example/outputs/ with the installed PandaMap.
# Run from the repository root:  bash example/regenerate.sh
set -euo pipefail
cd "$(dirname "$0")/.."

run() {  # run <structure> <ligand>
  pandamap "example/$1.pdb" --ligand "$2" --outdir "example/outputs/$1" \
    --report --validate --plots --csv --json --score --3d --dpi 150 --quiet \
    > "example/outputs/$1/$1_interaction_score.txt"
}

rm -rf example/outputs
for name in 1m17 1els 4jmz complex A0152a; do mkdir -p "example/outputs/$name"; done

run 1m17    AQ4   # EGFR kinase with erlotinib
run 1els    PAH   # enolase with a phosphonate inhibitor and two metal ions
run 4jmz    HEM   # heme in a peroxidase
run complex PFL   # propofol at a subunit interface (two chains)
run A0152a  LIG   # ligand with a structural zinc site elsewhere in the protein

# Batch mode over the whole folder: two combined tables, no images
pandamap example/ --outdir example/outputs/batch --diagrams none --quiet

# Water bridges with 3D-RISM waters: PLIP angle test, then distances only
wb() {  # wb <folder> [extra options]
  local out="example/water_bridge/$1"; shift
  rm -rf "$out"; mkdir -p "$out"
  pandamap example/water_bridge/complex_rism_waters.pdb --ligand UNK --outdir "$out" \
    --report --validate --plots --csv --json --score --3d --dpi 150 --quiet "$@" \
    > "$out/complex_rism_waters_interaction_score.txt"
}
wb angle_test
wb distance_only --water-distance-only

# The three 1M17 diagrams in each colour scheme (from PandaMap-Color)
rm -rf example/color_schemes; mkdir -p example/color_schemes
for scheme in default colorblind monochrome dark publication; do
  pandamap example/1m17.pdb --ligand AQ4 --diagrams all --color-scheme "$scheme" \
    --output "example/color_schemes/1m17_$scheme.png" --dpi 150 --quiet
done

# Chord diagram, hydration network map and difference diagram
rm -rf example/new_diagrams; mkdir -p example/new_diagrams
pandamap example/1m17.pdb --ligand AQ4 --diagrams chord \
  --output example/new_diagrams/1m17_chord.png --dpi 150 --quiet
pandamap example/1els.pdb --ligand PAH --diagrams hydration \
  --output example/new_diagrams/1els_hydration.png --dpi 150 --quiet
pandamap example/water_bridge/complex_rism_waters.pdb --ligand UNK --diagrams hydration \
  --output example/new_diagrams/complex_rism_waters_hydration.png --dpi 150 --quiet
# the RISM complex with and without its waters: which contacts need them?
tmp=$(mktemp -d)
cp example/water_bridge/complex_rism_waters.pdb "$tmp/with_waters.pdb"
grep -v ' HOH ' example/water_bridge/complex_rism_waters.pdb > "$tmp/no_waters.pdb"
pandamap "$tmp/with_waters.pdb" --ligand UNK --diagrams none --compare "$tmp/no_waters.pdb" \
  --outdir example/new_diagrams --dpi 150 --quiet
rm -rf "$tmp"
# Seven more views of the same contacts (rdkit needs RDKit; the SMILES fixes its bond orders)
ERLOTINIB='COCCOc1cc2ncnc(Nc3cccc(C#C)c3)c2cc1OCCOC'
for style in contour pharmacophore rdkit matrix sequence flow geometry; do
  pandamap example/1m17.pdb --ligand AQ4 --diagrams "$style" --smiles "$ERLOTINIB" \
    --output "example/new_diagrams/1m17_$style.png" --dpi 150 --quiet
  cp "example/new_diagrams/1m17_$style.png" "docs/images/${style}_1m17.png"
done
# Interactive network page and TikZ picture (the scene scripts hold absolute paths, so not kept here)
pandamap example/1m17.pdb --ligand AQ4 --diagrams none --export network tikz \
  --output example/new_diagrams/1m17.png --quiet

# Real MD trajectory example (Rust spatial-hash + XTC engine, snapshots every 10 ns)
if [ -f example/step5_input.gro ] && [ -f example/step7_1.xtc ]; then
  pandamap example/step5_input.gro --traj example/step7_1.xtc \
    --every 10ns --outdir example/outputs/md_trajectory \
    --diagrams modern 3d --report --csv --json --dpi 150 --quiet
fi

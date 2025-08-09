from Bio import Phylo
import matplotlib.pyplot as plt

tree = Phylo.read("iguacu_phylo.treefile", "newick")
Phylo.draw(tree)
plt.show()

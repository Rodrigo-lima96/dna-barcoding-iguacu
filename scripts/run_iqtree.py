import subprocess
import argparse
import os

def run_iqtree(aligned_fasta, prefix="iqtree_out"):
    cmd = [
        "iqtree",
        "-s", aligned_fasta,
        "-m", "MFP",
        "-bb", "1000",
        "-alrt", "1000",
        "-pre", prefix
    ]
    process = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if process.returncode != 0:
        print("Erro ao rodar IQ-TREE:")
        print(process.stderr)
        return False
    else:
        print(f"IQ-TREE finalizado com sucesso. Arquivos gerados com prefixo: {prefix}")
        return True

def main():
    parser = argparse.ArgumentParser(description="Rodar IQ-TREE para construção da árvore filogenética")
    parser.add_argument("--input", required=True, help="Arquivo FASTA alinhado")
    parser.add_argument("--prefix", default="iqtree_out", help="Prefixo dos arquivos de saída")
    args = parser.parse_args()

    success = run_iqtree(args.input, args.prefix)
    if not success:
        print("Falha na execução do IQ-TREE.")
    else:
        print(f"Árvore pronta: {args.prefix}.treefile")

if __name__ == "__main__":
    main()

import subprocess
import argparse

def run_mafft(input_fasta, output_fasta):
    cmd = ["mafft", "--auto", input_fasta]
    with open(output_fasta, "w") as out_f:
        process = subprocess.run(cmd, stdout=out_f, stderr=subprocess.PIPE, text=True)
    if process.returncode != 0:
        print("Erro ao rodar MAFFT:")
        print(process.stderr)
    else:
        print(f"Alinhamento salvo em {output_fasta}")

def main():
    parser = argparse.ArgumentParser(description="Alinhar sequências com MAFFT")
    parser.add_argument("--input", required=True, help="Arquivo FASTA de entrada")
    parser.add_argument("--output", required=True, help="Arquivo FASTA alinhado de saída")
    args = parser.parse_args()

    run_mafft(args.input, args.output)

if __name__ == "__main__":
    main()

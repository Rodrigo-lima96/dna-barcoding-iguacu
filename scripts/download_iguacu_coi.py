#!/usr/bin/env python3
"""
download_iguacu_coi.py
Busca sequências COI para todas as espécies da lista da bacia do Rio Iguaçu.

Dependências:
pip install biopython pandas

Uso:
python3 download_iguacu_coi.py --species_list species_list_iguacu.txt --max_per_species 10 --min_len 500 --out iguacu_coi_all.fasta --stats iguacu_coi_stats.csv
"""

import argparse
import time
import hashlib
from Bio import Entrez, SeqIO
import pandas as pd

# Configure aqui seu e-mail e API key (NCBI)
EMAIL = "rodrigo-l@outlook.com"
API_KEY = "f1f931c4c745deddb5a482ad26d38f712108"

def search_ncbi(term, db="nucleotide", retmax=200):
    handle = Entrez.esearch(db=db, term=term, retmax=retmax)
    record = Entrez.read(handle)
    handle.close()
    return record.get("IdList", [])

def fetch_fasta(ids, db="nucleotide", batch=50, sleep=0.4):
    seqs = []
    for i in range(0, len(ids), batch):
        batch_ids = ids[i:i+batch]
        handle = Entrez.efetch(db=db, id=",".join(batch_ids), rettype="fasta", retmode="text")
        records = list(SeqIO.parse(handle, "fasta"))
        handle.close()
        seqs.extend(records)
        time.sleep(sleep)
    return seqs

def filter_and_dedup(seqs, min_len=400):
    kept = []
    seen = set()
    for r in seqs:
        seq_str = str(r.seq).upper().replace("N", "")
        if len(seq_str) < min_len:
            continue
        h = hashlib.sha256(seq_str.encode()).hexdigest()
        if h in seen:
            continue
        seen.add(h)
        # normalize header: keep accession only
        r.id = r.id.split("|")[-1]
        r.description = r.description
        kept.append(r)
    return kept

def main():
    parser = argparse.ArgumentParser(description="Busca COI para espécies da bacia do Rio Iguaçu.")
    parser.add_argument("--species_list", required=True, help="Arquivo txt com lista de espécies (uma por linha).")
    parser.add_argument("--out", default="iguacu_coi_all.fasta", help="Arquivo FASTA de saída consolidado.")
    parser.add_argument("--stats", default="iguacu_coi_stats.csv", help="Arquivo CSV de estatísticas por espécie.")
    parser.add_argument("--min_len", type=int, default=500, help="Comprimento mínimo da sequência para manter.")
    parser.add_argument("--max_per_species", type=int, default=10, help="Máximo de sequências a buscar por espécie.")
    args = parser.parse_args()

    Entrez.email = EMAIL
    Entrez.api_key = API_KEY

    with open(args.species_list) as f:
        species = [line.strip() for line in f if line.strip()]

    all_seqs = []
    stats = []

    for sp in species:
        query = f'("{sp}"[Organism]) AND (COI OR COX1 OR cytochrome oxidase I)'
        print(f"Buscando: {sp}")
        try:
            ids = search_ncbi(query, retmax=args.max_per_species)
        except Exception as e:
            print(f"Erro na busca para {sp}: {e}")
            ids = []

        n_found = len(ids)
        if n_found == 0:
            print(f"Nenhuma sequência encontrada para {sp}.")
            stats.append({"species": sp, "found": 0, "after_filter": 0})
            continue

        try:
            seqs = fetch_fasta(ids, sleep=0.4)
        except Exception as e:
            print(f"Erro no fetch para {sp}: {e}")
            seqs = []

        seqs_filtered = filter_and_dedup(seqs, min_len=args.min_len)
        n_filtered = len(seqs_filtered)
        print(f"{n_found} sequências encontradas, {n_filtered} após filtro para {sp}.")

        all_seqs.extend(seqs_filtered)
        stats.append({"species": sp, "found": n_found, "after_filter": n_filtered})

        time.sleep(1)  # pausa entre espécies para respeitar limite NCBI

    print(f"Total de sequências após filtro: {len(all_seqs)}")
    print(f"Salvando arquivo FASTA em {args.out}")
    with open(args.out, "w") as fh:
        SeqIO.write(all_seqs, fh, "fasta")

    print(f"Salvando estatísticas em {args.stats}")
    df = pd.DataFrame(stats)
    df.to_csv(args.stats, index=False)

if __name__ == "__main__":
    main()

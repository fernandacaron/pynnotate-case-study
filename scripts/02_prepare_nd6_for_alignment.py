#!/usr/bin/env python3
"""
Reverse-complement inplace para FASTA(s) de um gene específico.

Exemplos:
  python3 rc_gene_inplace.py --input_dir 2_genes_padronizados/genes_padronizados --gene ND6
  python3 rc_gene_inplace.py --input_dir . --gene cytb

O script procura recursivamente por *.fasta, *.fas, *.fa, *.fna
e seleciona arquivos cujo nome contenha o padrão do gene (case-insensitive).
Para cada arquivo, aplica reverse-complement em todas as sequências e sobrescreve o arquivo.
"""

from __future__ import annotations
import argparse
from pathlib import Path

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord


FASTA_EXTS = (".fasta", ".fas", ".fa", ".fna")


def find_gene_fastas(input_dir: Path, gene: str) -> list[Path]:
    gene_lc = gene.lower()
    hits: list[Path] = []
    for p in input_dir.rglob("*"):
        if p.is_file() and p.suffix.lower() in FASTA_EXTS:
            if gene_lc in p.name.lower():
                hits.append(p)
    # ordena pra ficar reprodutível
    return sorted(hits)


def rc_inplace_fasta(path: Path) -> int:
    """
    Aplica reverse-complement em todas as sequências do FASTA e sobrescreve o arquivo.
    Retorna número de registros processados.
    """
    tmp = path.with_suffix(path.suffix + ".tmp")
    bak = path.with_suffix(path.suffix + ".bak")

    # backup do original
    path.replace(bak)

    records_out = []
    for rec in SeqIO.parse(str(bak), "fasta"):
        rc_seq = rec.seq.reverse_complement()
        rec_rc = SeqRecord(rc_seq, id=rec.id, name=rec.name, description=rec.description)
        records_out.append(rec_rc)

    SeqIO.write(records_out, str(tmp), "fasta")
    tmp.replace(path)

    # remove backup (mantém só o arquivo original sobrescrito)
    bak.unlink(missing_ok=True)
    return len(records_out)


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Reverse-complement inplace para arquivos FASTA/FAS de um gene (por padrão no nome do arquivo)."
    )
    ap.add_argument("--input_dir", required=True, help="Pasta onde buscar (recursivo).")
    ap.add_argument("--gene", required=True, help="Padrão do gene (ex.: ND6, ND5, cytb, 16S).")
    args = ap.parse_args()

    input_dir = Path(args.input_dir).expanduser().resolve()
    if not input_dir.exists() or not input_dir.is_dir():
        raise NotADirectoryError(f"--input_dir não é uma pasta válida: {input_dir}")

    gene = args.gene.strip()
    if not gene:
        raise ValueError("--gene não pode ser vazio.")

    files = find_gene_fastas(input_dir, gene)
    if not files:
        exts = ", ".join(FASTA_EXTS)
        raise FileNotFoundError(
            f"Nenhum arquivo ({exts}) contendo '{gene}' no nome foi encontrado em: {input_dir}"
        )

    print(f"Encontrados {len(files)} arquivo(s) para gene='{gene}' em {input_dir}:")
    total_records = 0
    for f in files:
        n = rc_inplace_fasta(f)
        total_records += n
        print(f"  OK  {f}  ({n} seqs)")

    print(f"\nConcluído: {len(files)} arquivo(s) sobrescritos; {total_records} sequências processadas.")


if __name__ == "__main__":
    main()
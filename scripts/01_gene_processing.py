import argparse
from pathlib import Path
import os
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
from collections import defaultdict, Counter
from Bio.Align import MultipleSeqAlignment, PairwiseAligner
from Bio.SeqUtils import seq1
import re
from statistics import stdev
import subprocess
import tempfile
from concurrent.futures import ProcessPoolExecutor
from glob import glob
from tqdm import tqdm

# Aqui usamos os aliases já presentes no script original
GENE_ALIASES = {
    "12S": ["12 S RIBOSOMAL RNA", "12S", "12S RIBOSOMAL RNA", "12S RIBOSORMAL RNA", "12S RRN", "12S RRNA", "12S SMALL SUBUNIT RIBOSOMAL RNA", "12S-RRNA", "12SRRN", "12SRRNA", "12S_RIBOSOMAL_RNA", "12S_RRN", "MT-RNR1", "MTRNR1", "RNS", "RRN12", "RRNA-12S", "RRNAS", "RRNS", "S RRNA", "S-RRNA", "SMALL RIBOSOMAL RNA SUBUNIT RNA", "SMALL SUBUNIT RIBOSOMAL RNA", "SMALL SUBUNIT RIBOSORMAL RNA", "SMALL SUBUNIT RRNA", "SSU", "SSU RRNA", "12S ribosoma RNA"],
    "16S": ["16 S RIBOSOMAL RNA", "16RRN", "16S", "16S RIBOSOMAL RNA", "16S RRN", "16S RRNA", "16S LARGE SUBUNIT RIBOSOMAL RNA", "16S-RRNA", "16SRRN", "16SRRNA", "16S_RIBOSOMAL_RNA", "16S_RRN", "L RRNA", "L-RNA", "L-RRNA", "LARGE RIBOSOMAL RNA SUBUNIT RNA", "LARGE SUBUNIT RIBOSOMAL RNA", "LSU", "LSU RRNA", "MT-RNR2", "MTRNR2", "RNL", "RRL", "RRN16", "RRNAL", "RRNL", "16S ribosomalRNA", "16S bibosomal RNA"],
    "COI": ["CO I", "CO-I", "CO1", "COI", "COX I", "COX-I", "COX1", "COXI", "CYTOCHROME C OXIDASE SUBUNIT 1", "CYTOCHROME C OXIDASE SUBUNIT I", "CYTOCHROME C OXIDASE SUBUNIT1", "CYTOCHROME OXIDASE C SUBUNIT 1", "CYTOCHROME OXIDASE I", "CYTOCHROME OXIDASE SUBUNIT 1", "CYTOCHROME OXIDASE SUBUNIT I", "CYTOCHROME OXIDASE SUBUNIT1", "MT-CO1"],
    "COII": ["CO II", "CO2", "COII", "COX II", "COX-II", "COX2", "COXII", "CYTOCHROME C OXIDASE SUBUNIT 2", "CYTOCHROME C OXIDASE SUBUNIT II", "CYTOCHROME C OXIDASE SUBUNIT2", "CYTOCHROME OXIDASE II", "CYTOCHROME OXIDASE SUBUNIT 2", "CYTOCHROME OXIDASE SUBUNIT II", "CYTOCHROME OXIDASE SUBUNIT2", "MT-CO2"],
    "COIII": ["CO III", "CO3", "CO3 SUBUNIT 3", "COIII", "COX III", "COX-III", "COX3", "COXIII", "CYTOCHROME C OXIDASE SUBUNIT 3", "CYTOCHROME C OXIDASE SUBUNIT III", "CYTOCHROME C OXIDASE SUBUNIT3", "CYTOCHROME OXIDASE C SUBUNIT 3", "CYTOCHROME OXIDASE III", "CYTOCHROME OXIDASE SUBUNIT 3", "CYTOCHROME OXIDASE SUBUNIT III", "CYTOCHROME OXIDASE SUBUNIT3", "MT-CO3"],
    "CYTB": ["CB", "COB", "CTYB", "CYB", "CYT B", "CYT-B", "CYTB", "CYTOCHOROME B", "CYTOCHROME", "CYTOCHROME B", "CYT_B", "MT-CYB", "MT-CYTB"],
    "ND1": ["MT-ND1", "MTND1", "NAD1", "NADH DEHYDROGENASE 1", "NADH DEHYDROGENASE SUBUNIT 1", "NADH DEHYDROGENASE SUBUNIT I", "NADH DEHYDROGENASE SUBUNIT1", "NADH SUBUNIT 1", "NADH-1", "NADH1", "ND1"],
    "ND2": ["MT-ND2", "NAD2", "NADH DEHYDROGENASE SUBUNIT 2", "NADH DEHYDROGENASE SUBUNIT II", "NADH DEHYDROGENASE SUBUNIT2", "NADH SUBUNIT 2", "NADH2", "ND2"],
    "ND3": ["MT-ND3", "NAD3", "NADH DEHYDROGENASE SUBUNIT 3", "NADH DEHYDROGENASE SUBUNIT III", "NADH DEHYDROGENASE SUBUNIT3", "NADH SUBUNIT 3", "NADH3", "ND3", "ND3_1"],
    "ND4": ["4", "MT-ND4", "NAD4", "NADH DEHYDROGENASE SUBUNIT 4", "NADH DEHYDROGENASE SUBUNIT IV", "NADH DEHYDROGENASE SUBUNIT4", "NADH SUBUNIT 4", "NADH4", "ND4"],
    "ND4L": ["MT-ND4L", "NAD4L", "NADH DEHYDROGENASE SUBUNIT 4 L", "NADH DEHYDROGENASE SUBUNIT 4L", "NADH DEHYDROGENASE SUBUNIT IV L", "NADH DEHYDROGENASE SUBUNIT4L", "NADH SUBUNIT 4L", "NADH4L", "ND4L"],
    "ND5": ["MT-ND5", "NAD5", "NADH DEHYDROGENASE SUBUNIT 5", "NADH DEHYDROGENASE SUBUNIT V", "NADH DEHYDROGENASE SUBUNIT5", "NADH SUBUNIT 5", "NADH5", "ND5"],
    "ND6": ["MT-ND6", "NAD6", "NADH DEHYDROGENASE SUBUNIT 6", "NADH DEHYDROGENASE SUBUNIT VI", "NADH DEHYDROGENASE SUBUNIT6", "NADH SUBUNIT 6", "NADH6", "ND6"],
    "ATP6": ["APT6", "AT6", "ATP SYNTHASE 6", "ATP SYNTHASE F0 SUBUNIT 6", "ATP SYNTHASE SUBUNIT 6", "ATP SYTHASE SUBUNIT 6", "ATP6", "ATPASE 6", "ATPASE SUBUNIT 6", "ATPASE6", "F0-ATP SYNTHASE SUBUNIT6", "MT-ATP6", "MTATP6"],
    "ATP8": ["APT8", "AT8", "ATP SYNTHASE 8", "ATP SYNTHASE F0 SUBUNIT 8", "ATP SYNTHASE SUBUNIT 8", "ATP SYTHASE SUBUNIT 8", "ATP8", "ATPASE 8", "ATPASE SUBUNIT 8", "ATPASE8", "F0-ATP SYNTHASE SUBUNIT8", "MT-ATP8", "MTATP8"],
    "tRNA-Ala": ["TRNA", "TRNA ALA", "TRNA TGC", "TRNA(UGC)", "TRNA-ALA", "TRNA-UGC", "TRNA_ALA", "TRNA(TGC)", "TRNA-TGC"],
    "tRNA-Arg": ["TRNA ARG", "TRNA-ARG", "TRNA_ARG", "TRNR", "TRNR TCG", "TRNR(UCG)", "TRNR-UCG", "TRNA(TCG)", "TRNR(TCG)", "TRNR-TCG"],
    "tRNA-Asn": ["TRNA ASN", "TRNA-ASN", "TRNA_ASN", "TRNA-ASX", "TRNN", "TRNN GTT", "TRNN(GUU)", "TRNN-GUU", "TRNN(GTT)", "TRNN-GTT"],
    "tRNA-Asp": ["TRNA ASP", "TRNA-ASP", "TRNA_ASP", "TRND", "TRND GTC", "TRND(GUC)", "TRND-GUC", "TRND(GAC)", "TRND(GTC)", "TRND-GTC"],
    "tRNA-Cys": ["TRNA CYS", "TRNA-CYS", "TRNA_CYS", "TRNC", "TRNC GCA", "TRNC(GCA)", "TRNC-GCA", "TRNA(GCA)"],
    "tRNA-Gln": ["TRNA GLN", "TRNA-GLN", "TRNA_GLN", "TRNQ", "TRNQ TTG", "TRNQ(UUG)", "TRNQ-UUG", "TRNQ(TTG)", "TRNQ-TTG"],
    "tRNA-Glu": ["TRNA-GLU", "TRNA_GLU", "TRNE", "TRNE TTCTRNA GLU", "TRNE(UUC)", "TRNE-UUC", "TRNE(TTC)", "TRNE-TTC"],
    "tRNA-Gly": ["TRNA-GLY", "TRNA_GLY", "TRNG", "TRNG TCCTRNA GLY", "TRNG(UCC)", "TRNG-UCC", "TRNG(TCC)", "TRNG-TCC"],
    "tRNA-His": ["TRNA HIS", "TRNA-HIS", "TRNA_HIS", "TRNH", "TRNH GTG", "TRNH(GUG)", "TRNH-GUG", "TRNH(GTG)", "TRNH-GTG"],
    "tRNA-Ile": ["TRNA ILE", "TRNA-ILE", "TRNA_ILE", "TRNI", "TRNI GAT", "TRNI(GAU)", "TRNI-GAU", "TRNI(GAT)", "TRNI-GAT"],
    "tRNA-Leu": ["TRNA-LEU", "TRNA_LEU", "TRNL", "TRNA LEU(CUN)", "TRNA-LEU (CUN)", "TRNA-LEU(CUN)", "TRNL (CUN)", "TRNL(CUN)", "TRNL TAG", "TRNL(UAG)", "TRNL-UAG", "TRNL-TAG", "TRNL1", "TRNL1(TAG)", "TRNL(TAG)", "TRNA LEU(UUR)", "TRNA-LEU (UUR)", "TRNA-LEU(UUR)", "TRNL (UUR)", "TRNL(UUR)", "TRNL2", "TRNL2(TAA)", "TRNL2(TTA)"],
    "tRNA-Lys": ["TRNA-LYS", "TRNA_LYS", "TRNK", "TRNK TTTTRNA LYS", "TRNK(UUU)", "TRNK-UUU", "TRNK(TTT)", "TRNK-TTT"],
    "tRNA-Met": ["TRNA MET", "TRNA-MET", "TRNA_MET", "TRNM", "TRNM CAT", "TRNM(CAU)", "TRNM-CAU", "TRNM(CAT)", "TRNM-CAT", "TRNM_1(CAT)"],
    "tRNA-Phe": ["TRNA-PHE", "TRNA_PHE", "TRNF GAA", "TRNF(GAA)", "TRNF-GAA"],
    "tRNA-Pro": ["PROLINE TRNA", "TRNA PRO", "TRNA-PRO", "TRNA_PRO", "TRNP TGG", "TRNP(UGG)", "TRNP-UGG", "TRNP(TGG)", "TRNP-TGG"],
    "tRNA-Ser": ["TRNA SER (AGY)", "TRNA SER(UCN)", "TRNA-SER", "TRNA-SER (UCN)", "TRNA-SER(AGY)", "TRNA-SER(UCN)", "TRNA_SER", "TRNA_SER (AGY)", "TRNS", "TRNS GCT", "TRNS(GCU)", "TRNS(UGA)", "TRNS-UGA", "trnS1(gct)"],
    "tRNA-Thr": ["THREONINE TRNA", "TRNA THR", "TRNA-THR", "TRNA_THR", "TRNT TGT", "TRNT(UGU)", "TRNT-UGU", "TRNT(TGT)"],
    "tRNA-Trp": ["TRNA TRP", "TRNA-TRP", "TRNA_TRP", "TRNW", "TRNW TCA", "TRNW(UCA)", "TRNW-UCA", "TRNW(TCA)", "TRNW(TGA)", "TRNW-TCA"],
    "tRNA-Tyr": ["TRNA TYR", "TRNA-TYR", "TRNA_TYR", "TRNY", "TRNY GTA", "TRNY(GUA)", "TRNY-GUA", "TRNY(GTA)", "TRNY(TAC)", "TRNY-GTA"],
    "tRNA-Val": ["TRNA-VAL", "TRNA_VAL", "TRNV", "TRNV TAC", "TRNV(UAC)", "TRNV-UAC", "TRNV(TAC)", "TRNV-TAC"]
    }

def normalizar_nome(nome):
    return nome.upper().replace(" ", "").replace("-", "").replace("_", "")

def comparar_com_referencia(seq_alvo, seq_referencia, mode="local", delta_min=5.0):
    aligner = PairwiseAligner()
    aligner.mode = mode  # "local" funciona melhor pra fragmentos
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -2
    aligner.extend_gap_score = -0.5

    s_fw = aligner.score(str(seq_alvo), str(seq_referencia))
    s_rev = aligner.score(str(seq_alvo.reverse_complement()), str(seq_referencia))

    # Só chama "reverso" se ganhar por margem clara
    if (s_rev - s_fw) >= delta_min:
        return "reverso"
    else:
        return "correto"
    
def rodar_em_pasta(input_dir, reference_genome, pasta_saida, log_dir, threads):
    input_dir = Path(input_dir)
    fasta_files = []
    for ext in ("*.fasta", "*.fa", "*.fas"):
        fasta_files.extend(input_dir.glob(ext))
    
    if not fasta_files:
        print(f"[AVISO] Nenhum FASTA encontrado em {input_dir} (esperado .fasta/.fa/.fas).")
        return
    genome_record_path = Path(reference_genome)

    with ProcessPoolExecutor(max_workers=threads) as executor:
        futures = [
            executor.submit(
                tarefa_processar_fasta,
                str(f),
                str(genome_record_path),
                pasta_saida,
                log_dir
            )
            for f in fasta_files
        ]
        for fut in futures:
            fut.result()

def tarefa_processar_fasta(fasta_path_str, genome_record_path_str, pasta_saida, log_dir):
    fasta_path = Path(fasta_path_str)
    genome_record_path = Path(genome_record_path_str)
    genome_record = SeqIO.read(genome_record_path, "genbank")

    gene = fasta_path.stem
    gene = re.sub(r"(_corrigido)?$", "", gene, flags=re.IGNORECASE)
    gene = re.sub(r"_\d+$", "", gene)          # remove _70, _85 etc
    print(f"[INFO] Processando {gene}")
    ref_seq, ref_nome, strand_ref = encontrar_gene_no_genoma(genome_record, gene)
    if not ref_seq:
        print(f"[AVISO] Gene {gene} não encontrado no genoma de referência")
        return

    sequencias = list(SeqIO.parse(fasta_path, "fasta"))
    if not sequencias:
        return
        
    # Normaliza os cabeçalhos: remove sufixos _1, _2, etc.
    for r in sequencias:
        if re.search(r"_\d{1}$", r.id):
            r.id = re.sub(r"_\d{1}$", "", r.id)
        r.description = r.id
        
    # Remove duplicatas com mesmo cabeçalho (mantém a mais longa; se iguais, mantém a primeira)
    seq_por_id = {}
    duplicadas = []
    
    for r in sequencias:
        if r.id in seq_por_id:
            atual = seq_por_id[r.id]
            if len(r.seq) > len(atual.seq):
                duplicadas.append(atual.id)
                seq_por_id[r.id] = r
            elif len(r.seq) < len(atual.seq):
                duplicadas.append(r.id)
                continue
            else:
                duplicadas.append(r.id)
        else:
            seq_por_id[r.id] = r
        
    sequencias = list(seq_por_id.values())   

    # Filtro de tamanho
    comprimentos = [sum(1 for c in str(r.seq).upper() if c in "ATCG") for r in sequencias]
    media = sum(comprimentos) / len(comprimentos)
    desvio = stdev(comprimentos) if len(comprimentos) > 1 else 0
    limite_max = media + 10 * desvio
    limite_min = media * 0.2

    seqs_filtradas = []
    removidas_longa = 0
    removidas_curta = 0
    for r, l in zip(sequencias, comprimentos):
        if l > limite_max:
            removidas_longa += 1
            continue
        if l < limite_min:
            removidas_curta += 1
            continue
        seqs_filtradas.append(r)

    if not seqs_filtradas:
        return

    sequencias = seqs_filtradas

    corrigidas, revertidas = [], []

    for r in sequencias:
        orientacao = comparar_com_referencia(r.seq, ref_seq)
        corrigido = False
        if orientacao == 'reverso':
            r.seq = r.seq.reverse_complement()
            revertidas.append(r.id)
            corrigido = True
        corrigidas.append(r)

    os.makedirs(pasta_saida, exist_ok=True)
    SeqIO.write(corrigidas, Path(pasta_saida) / fasta_path.name, "fasta")

    os.makedirs(log_dir, exist_ok=True)
    with open(Path(log_dir) / f"{gene}_orientacao.log", "w") as logf:
        logf.write(f"[GENE]: {gene}\n")
        logf.write(f"[REFERÊNCIA]: {ref_nome}\n")
        logf.write(f"[TOTAL]: {len(sequencias)}\n")
        logf.write(f"[REMOVIDAS_LONGAS]: {removidas_longa}\n")
        logf.write(f"[REMOVIDAS_CURTAS]: {removidas_curta}\n")
        if duplicadas:
            logf.write(f"[DUPLICATAS_POR_ID_REMOVIDAS]: {len(duplicadas)}\n")
            logf.write("\n".join(duplicadas) + "\n")
        else:
            logf.write("[DUPLICATAS_POR_ID_REMOVIDAS]: 0\nNenhuma duplicata foi removida.\n")
        if revertidas:
            logf.write(f"[REVERTIDAS]: {len(revertidas)}\n")
            logf.write("\n".join(revertidas) + "\n")
        else:
            logf.write("[REVERTIDAS]: 0\nNenhuma sequência foi revertida.\n")

def encontrar_gene_no_genoma(genome_record, gene_key):
    aliases = GENE_ALIASES.get(gene_key.upper(), [gene_key])
    aliases = [normalizar_nome(a) for a in aliases]
    for feature in genome_record.features:
        if feature.type not in ["CDS", "rRNA", "tRNA", "gene"]:
            continue
        for key in ["gene", "product", "note"]:
            if key in feature.qualifiers:
                nome_bruto = feature.qualifiers[key][0]
                if normalizar_nome(nome_bruto) in aliases:
                    seq = feature.extract(genome_record.seq)
                    strand = feature.location.strand
                    if strand == -1:
                        seq = seq.reverse_complement()
                    return seq, nome_bruto, strand
    return None, None, None

def extrair_genes_da_referencia(genome_record):
    genes_extraidos = {}
    print("[INFO] Extraindo genes da referência...")
    for gene_key in GENE_ALIASES:
        seq, nome_bruto, strand = encontrar_gene_no_genoma(genome_record, gene_key)
        if seq:
            print(f"  [✔] Gene encontrado: {gene_key} ({nome_bruto})")
            genes_extraidos[gene_key] = seq
        else:
            print(f"  [✘] Gene não encontrado: {gene_key}")
    return genes_extraidos

def localizar_match(ref_seq, query_seq, return_alignment=False):

    aligner = PairwiseAligner()
    aligner.mode = "local"
    alignments = aligner.align(str(ref_seq), str(query_seq))
    
    if not alignments:
        raise ValueError("Sem alinhamento encontrado.")
    aln = alignments[0]
    start = aln.path[0][1]
    end = aln.path[-1][1]
    sub_seq = query_seq[start:end]

    if return_alignment:
        return sub_seq, aln.seqA, aln.seqB
    return sub_seq

def mapear_genes_em_genomas_brutos(input_path, ref_gb, output_dir, log_dir, map_method="local"):

    min_length = 300
    min_identity = 0.9

    input_path = Path(input_path)
    output_dir = Path(output_dir)
    log_dir = Path(log_dir)
    os.makedirs(output_dir, exist_ok=True)
    os.makedirs(log_dir, exist_ok=True)

    print(f"[INFO] Lendo genoma de referência: {ref_gb}")
    ref_record = SeqIO.read(ref_gb, "genbank")
    genes_referencia = extrair_genes_da_referencia(ref_record)
    arquivos = [input_path] if input_path.is_file() else list(input_path.glob("*.fasta"))
    genes_globais = defaultdict(list)

    for arquivo in arquivos:
        print(f"[INFO] Processando arquivo: {arquivo.name}")
        registros = list(SeqIO.parse(arquivo, "fasta"))

        for record in registros:
            bruto_seq = record.seq
            base_name = record.id
            print(f"\n[INFO] → Processando sequência: {base_name}")
            genes_encontrados, genes_ausentes = [], []

            for gene, ref_seq in genes_referencia.items():
                print(f"  [🧬] Buscando gene: {gene}")
                try:
                    sub_seq, identity = None, 0.0

                    if map_method == "local":
                        aligner = PairwiseAligner()
                        aligner.mode = "local"
                        alignments = aligner.align(str(ref_seq), str(bruto_seq))  # ou bruto_seq
                        if not alignments:
                            raise ValueError("Sem alinhamento.")
                        aln = alignments[0]
                        start = aln.path[0][1]
                        end = aln.path[-1][1]
                        sub_seq = bruto_seq[start:end]
                        
                        matches = sum(a == b for a, b in zip(aln.seqA, aln.seqB))
                        identity = matches / len(aln.seqA)

                    elif map_method == "mafft":
                        with tempfile.TemporaryDirectory() as tmpdir:
                            query_fa = Path(tmpdir) / "query.fasta"
                            target_fa = Path(tmpdir) / "target.fasta"
                            aln_out = Path(tmpdir) / "aln.fasta"

                            SeqIO.write(SeqRecord(ref_seq, id="REF", description=""), query_fa, "fasta")
                            SeqIO.write(SeqRecord(bruto_seq, id="TARGET", description=""), target_fa, "fasta")

                            subprocess.run(["mafft", "--quiet", "--localpair", "--maxiterate", "1000",
                                            "--adjustdirection", "--anysymbol", "--preservecase",
                                            "--inputorder", "--thread", "1",
                                            "--merge", str(query_fa), str(target_fa)],
                                           stdout=open(aln_out, "w"), check=True)

                            aligned = list(SeqIO.parse(aln_out, "fasta"))
                            aligned_dict = {r.id: str(r.seq) for r in aligned}
                            if "REF" in aligned_dict and "TARGET" in aligned_dict:
                                aligned_ref = aligned_dict["REF"]
                                aligned_tar = aligned_dict["TARGET"]
                                matches = sum(a == b for a, b in zip(aligned_ref, aligned_tar) if a != '-' and b != '-')
                                identity = matches / len(aligned_ref.replace("-", ""))
                                start = aligned_tar.find(aligned_tar.replace("-", "").lstrip("-"))
                                end = len(aligned_tar) - aligned_tar[::-1].find(aligned_tar[::-1].replace("-", "").lstrip("-"))
                                sub_seq = bruto_seq[start:end]

                    else:
                        raise ValueError(f"Método de mapeamento inválido: {map_method}")

                    if sub_seq is None or len(sub_seq) < min_length:
                        print(f"    [⚠️] Gene {gene} muito curto (<{min_length}bp). Ignorado.")
                        genes_ausentes.append(gene)
                        continue

                    if identity < min_identity:
                        print(f"    [⚠️] Gene {gene} com identidade baixa ({identity:.2%}). Ignorado.")
                        genes_ausentes.append(gene)
                        continue

                    out_record = SeqRecord(sub_seq, id=base_name, description="")
                    genes_globais[gene].append(out_record)
                    genes_encontrados.append(gene)
                    print(f"    [✔] Gene {gene} extraído com sucesso. Identidade: {identity:.2%}")

                except Exception as e:
                    print(f"    [✘] Erro ao mapear {gene}: {e}")
                    genes_ausentes.append(gene)

            print(f"[✓] Finalizado {base_name}: {len(genes_encontrados)} genes extraídos, {len(genes_ausentes)} ausentes.")

            with open(log_dir / f"{base_name}_map.log", "w") as log:
                log.write(f"[GENOMA]: {base_name}\n")
                log.write(f"[ENCONTRADOS]: {len(genes_encontrados)}\n")
                log.write(", ".join(genes_encontrados) + "\n")
                log.write(f"[AUSENTES]: {len(genes_ausentes)}\n")
                log.write(", ".join(genes_ausentes) + "\n")

    for gene, registros in genes_globais.items():
        if registros:
            out_path = output_dir / f"{gene}.fasta"
            SeqIO.write(registros, out_path, "fasta")
            print(f"[💾] Arquivo final salvo: {out_path} ({len(registros)} seqs)")
            
def mapear_genes_com_mafft(input_path, ref_gb, output_dir, log_dir):

    min_length = 300
    min_identity = 0.7

    input_path = Path(input_path)
    output_dir = Path(output_dir)
    log_dir = Path(log_dir)
    os.makedirs(output_dir, exist_ok=True)
    os.makedirs(log_dir, exist_ok=True)

    print(f"[INFO] Lendo genoma de referência: {ref_gb}")
    ref_record = SeqIO.read(ref_gb, "genbank")
    genes_referencia = extrair_genes_da_referencia(ref_record)

    arquivos = [input_path] if input_path.is_file() else list(input_path.glob("*.fasta"))
    genes_globais = defaultdict(list)

    for arquivo in arquivos:
        print(f"[INFO] Processando arquivo: {arquivo.name}")
        registros = list(SeqIO.parse(arquivo, "fasta"))

        for record in registros:
            bruto_seq = record.seq
            base_name = record.id
            print(f"\n[INFO] → Processando sequência: {base_name}")
            genes_encontrados = []
            genes_ausentes = []

            for gene, ref_seq in genes_referencia.items():
                print(f"  [🧬] Buscando gene: {gene}")
                try:
                    with tempfile.TemporaryDirectory() as tmpdir:
                        ref_path = Path(tmpdir) / "ref.fasta"
                        query_path = Path(tmpdir) / "query.fasta"
                        aln_path = Path(tmpdir) / "aln.fasta"

                        # Escreve arquivos temporários
                        SeqIO.write(SeqRecord(ref_seq, id="ref", description=""), ref_path, "fasta")
                        SeqIO.write(SeqRecord(bruto_seq, id="query", description=""), query_path, "fasta")

                        cmd = ["mafft", "--quiet", "--op", "1.0", "--ep", "0.25", "--globalpair", "--maxiterate", "1000", "--thread", "4",
                               "--addfragments", str(query_path), str(ref_path)]
                        with open(aln_path, "w") as fout:
                            subprocess.run(cmd, stdout=fout, stderr=subprocess.DEVNULL, check=True)

                        alinhados = list(SeqIO.parse(aln_path, "fasta"))
                        if len(alinhados) < 2:
                            raise ValueError("MAFFT falhou em alinhar dois registros.")

                        ref_aln = str(alinhados[0].seq)
                        qry_aln = str(alinhados[1].seq)

                        match_count = sum(a == b and a != '-' for a, b in zip(ref_aln, qry_aln))
                        aln_length = sum(a != '-' and b != '-' for a, b in zip(ref_aln, qry_aln))
                        identity = match_count / aln_length if aln_length else 0

                        if identity < min_identity:
                            print(f"    [⚠️] Gene {gene} com identidade baixa ({identity:.2%}). Ignorado.")
                            genes_ausentes.append(gene)
                            continue

                        # Recupera sequência alinhada (sem gaps) do query
                        aligned_seq = "".join([b for a, b in zip(ref_aln, qry_aln) if a != '-'])
                        if len(aligned_seq) < min_length:
                            print(f"    [⚠️] Gene {gene} muito curto ({len(aligned_seq)}bp). Ignorado.")
                            genes_ausentes.append(gene)
                            continue

                        out_record = SeqRecord(Seq(aligned_seq), id=base_name, description="")
                        genes_globais[gene].append(out_record)
                        genes_encontrados.append(gene)
                        print(f"    [✔] Gene {gene} extraído com sucesso. Identidade: {identity:.2%}")

                except Exception as e:
                    print(f"    [✘] Erro ao mapear {gene}: {e}")
                    genes_ausentes.append(gene)

            print(f"[✓] Finalizado {base_name}: {len(genes_encontrados)} genes extraídos, {len(genes_ausentes)} ausentes.")
            with open(log_dir / f"{base_name}_map_mafft.log", "w") as log:
                log.write(f"[GENOMA]: {base_name}\n")
                log.write(f"[ENCONTRADOS]: {len(genes_encontrados)}\n")
                log.write(", ".join(genes_encontrados) + "\n")
                log.write(f"[AUSENTES]: {len(genes_ausentes)}\n")
                log.write(", ".join(genes_ausentes) + "\n")

    # Escreve FASTAs finais por gene
    for gene, registros in genes_globais.items():
        if registros:
            out_path = output_dir / f"{gene}.fasta"
            SeqIO.write(registros, out_path, "fasta")
            print(f"[💾] Arquivo final salvo: {out_path} ({len(registros)} seqs)")
            
def mapear_genes_com_blast(frag_fasta, genes_ref_fasta, output_dir, min_identity=0.75, min_length=400):
    from pathlib import Path
    from collections import defaultdict
    from Bio import SeqIO
    import subprocess

    output_dir = Path(output_dir)
    output_dir.mkdir(exist_ok=True, parents=True)
    
    blastdb_dir = output_dir / "_blastdb"
    blastdb_dir.mkdir(parents=True, exist_ok=True)
    db_prefix = blastdb_dir / "sequences_db"
    
    for old in blastdb_dir.glob("sequences_db.n*"):
        try:
            old.unlink()
        except Exception:
            pass
    
    print(f"[INFO] Criando banco BLAST em: {db_prefix}")
    subprocess.run(["makeblastdb", "-in", str(frag_fasta), "-dbtype", "nucl", "-out", str(db_prefix)], check=True)

    print(f"[INFO] Rodando BLAST...")
    blast_out = output_dir / "blast_output.tsv"
    subprocess.run([
        "blastn", "-task", "blastn",
        "-query", genes_ref_fasta,
        "-db", str(db_prefix),
        "-out", str(blast_out),
        "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore",
        "-perc_identity", str(min_identity * 100),
        "-word_size", "7",
        "-gapopen", "5",
        "-gapextend", "2",
        "-penalty", "-3",
        "-reward", "2",
        "-max_target_seqs", "10000"
    ], check=True)

    print(f"[INFO] Lendo fragmentos de entrada...")
    seqs_dict = defaultdict(list)
    for record in SeqIO.parse(frag_fasta, "fasta"):
        seqs_dict[record.id].append(record)

    print(f"[INFO] Processando resultados do BLAST...")
    melhores_hits = {}  # (gene, target_id) → (bitscore, identity, aln_len, sstart, send)
    score_log = []
    ausentes = {}

    with open(blast_out) as f:
        for line in f:
            cols = line.strip().split("\t")
            gene, target_id = cols[0], cols[1]
            identity = float(cols[2]) / 100.0
            aln_len = int(cols[3])
            sstart = int(cols[8])
            send = int(cols[9])
            bitscore = float(cols[11])

            if aln_len < min_length or identity < min_identity:
                ausentes.setdefault(target_id, []).append(gene)
                continue

            key = (gene, target_id)
            atual = melhores_hits.get(key)
            if atual is None or bitscore > atual[0]:
                melhores_hits[key] = (bitscore, identity, aln_len, sstart, send)

    extraidos = {}
    for (gene, target_id), (bitscore, identity, aln_len, sstart, send) in melhores_hits.items():
        recs = seqs_dict.get(target_id, [])
        if not recs:
            continue
        seq = recs[0].seq
        sub_seq = seq[min(sstart, send) - 1:max(sstart, send)]
        if sstart > send:
            sub_seq = sub_seq.reverse_complement()
        extraidos.setdefault(gene, []).append((target_id, sub_seq))
        score_log.append((gene, target_id, identity, aln_len, sstart, send))

    extraidos = unir_fragmentos_gene_dict(extraidos)
    for gene, hits in extraidos.items():
        with open(output_dir / f"{gene}.fasta", "w") as f:
            for target_id, seq in hits:
                f.write(f">{target_id}\n{seq}\n")
        print(f"[💾] Gene {gene} salvo com {len(hits)} sequência(s)")

    with open(output_dir / "blast_scores.tsv", "w") as f:
        f.write("gene\tindividuo\tidentidade\tcomprimento\tsstart\tsend\n")
        for g, i, idn, l, s1, s2 in score_log:
            f.write(f"{g}\t{i}\t{idn:.2f}\t{l}\t{s1}\t{s2}\n")

    with open(output_dir / "genes_ausentes.tsv", "w") as f:
        f.write("individuo\tgenes_ausentes\n")
        for indiv, genes in ausentes.items():
            f.write(f"{indiv}\t{','.join(genes)}\n")

    print(f"[✓] BLAST finalizado com {sum(len(v) for v in extraidos.values())} genes extraídos.")
    
def construir_biblioteca_multireferencia(arquivos_gb):
    biblioteca = defaultdict(list)
    total_records = 0
    total_files_ok = 0

    for gb in arquivos_gb:
        try:
            records = list(SeqIO.parse(str(gb), "genbank"))
        except Exception as e:
            print(f"[AVISO] Não conseguiu ler {gb}: {e}")
            continue

        if not records:
            print(f"[AVISO] {gb} não contém registros GenBank parseáveis. Ignorando.")
            continue

        total_files_ok += 1

        for rec in records:
            # precisa ter features pra extrair genes
            if not getattr(rec, "features", None):
                continue

            total_records += 1

            for gene_key in GENE_ALIASES.keys():
                seq, _, _ = encontrar_gene_no_genoma(rec, gene_key)
                if seq:
                    biblioteca[gene_key].append(seq)

    if total_records == 0:
        raise ValueError(
            "[ERRO] Nenhum genoma válido foi carregado. "
            "Verifique se os .gb/.gbk têm FEATURES (CDS/rRNA/tRNA) e se estão no formato GenBank."
        )

    # opcional: remover genes sem nenhuma referência
    biblioteca = {g: refs for g, refs in biblioteca.items() if refs}

    print(f"[✓] Arquivos de referência lidos (com pelo menos 1 record): {total_files_ok}")
    print(f"[✓] Total de registros GenBank (records) lidos: {total_records}")
    print(f"[✓] Biblioteca montada com {len(biblioteca)} genes.")
    return biblioteca
        
def processo_blast_gene(
    gene,
    lista_refs,
    db_prefix,
    seqs_dict,
    output_dir,
    min_identity=0.75,
    min_length=400,
    strong_identity=0.85,
):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    out_strong = output_dir / f"{gene}_{int(strong_identity * 100)}.fasta"
    out_weak = output_dir / f"{gene}_{int(min_identity * 100)}.fasta"
    log_path = output_dir / f"{gene}_log.tsv"

    melhores_hits = {}  # indiv -> (sub_seq, bitscore, identity(0-1), ref_id)

    with tempfile.TemporaryDirectory() as tmpdir:
        tmpdir = Path(tmpdir)

        ref_fasta = tmpdir / "ref.fasta"
        ref_records = [
            SeqRecord(seq, id=f"{gene}_ref{i}", description="")
            for i, seq in enumerate(lista_refs)
        ]
        SeqIO.write(ref_records, ref_fasta, "fasta")

        blast_out = tmpdir / "blast.tsv"
        subprocess.run(
            [
                "blastn", "-task", "blastn",
                "-query", str(ref_fasta),
                "-db", str(db_prefix),
                "-out", str(blast_out),
                "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore",
                "-perc_identity", str(min_identity * 100),
                "-word_size", "7",
                "-gapopen", "5", "-gapextend", "2",
                "-penalty", "-3", "-reward", "2",
                "-max_target_seqs", "10000",
            ],
            check=True,
        )

        for line in blast_out.read_text().splitlines():
            cols = line.strip().split("\t")
            qseqid, sseqid = cols[0], cols[1]
            identity = float(cols[2]) / 100.0
            sstart = int(cols[8])
            send = int(cols[9])
            bitscore = float(cols[11])

            if identity < min_identity:
                continue

            # seqs_dict pode ser dict[id] = SeqRecord OU dict[id] = [SeqRecord,...]
            frag = seqs_dict.get(sseqid)
            if frag is None:
                continue
            fragmentos = frag if isinstance(frag, list) else [frag]

            for rec in fragmentos:
                seq = rec.seq
                start = min(sstart, send) - 1
                end = max(sstart, send)
                if start < 0:
                    start = 0
                sub_seq = seq[start:end]
                if sstart > send:
                    sub_seq = sub_seq.reverse_complement()

                if len(sub_seq) < min_length:
                    continue

                prev = melhores_hits.get(sseqid)
                if (prev is None) or (bitscore > prev[1]):
                    melhores_hits[sseqid] = (sub_seq, bitscore, identity, qseqid)

    # ✅ não cria arquivos vazios
    if not melhores_hits:
        return

    # escreve fraco sempre; forte só se passar strong_identity
    n_strong = 0
    with open(out_weak, "w") as fout_weak, open(log_path, "w") as logf:
        logf.write("gene\tindividuo\tidentidade\tlen\treferencia\n")
        for indiv, (seq, bitscore, identity, ref_id) in melhores_hits.items():
            fout_weak.write(f">{indiv}\n{seq}\n")
            if identity >= strong_identity:
                n_strong += 1
            logf.write(f"{gene}\t{indiv}\t{identity:.4f}\t{len(seq)}\t{ref_id}\n")

    if n_strong > 0:
        with open(out_strong, "w") as fout_strong:
            for indiv, (seq, bitscore, identity, ref_id) in melhores_hits.items():
                if identity >= strong_identity:
                    fout_strong.write(f">{indiv}\n{seq}\n")

def mapear_genes_com_blast_multiref(
    frag_fasta,
    biblioteca_ref_genes,
    output_dir,
    threads=4,
    min_identity=0.75,
    min_length=400,
    strong_identity=0.85,
    min_ref_coverage=0.3  # (mantido, mas não usado aqui)
):
    """
    BLAST multi-ref (gene -> várias refs) contra um FASTA de genomas/contigs.

    - Cria DB BLAST em output/_blastdb e usa -db apontando pro prefixo.
    - Paraleliza por gene via ProcessPoolExecutor (threads).
    - Não remove indivíduos por terem hits em múltiplos genes.
    - Não cria arquivos vazios (processo_blast_gene retorna se não houver hits).

    Nota: min_ref_coverage não está aplicado nesta versão paralela.
    """
    from concurrent.futures import ProcessPoolExecutor, as_completed

    output_dir = Path(output_dir)
    output_dir.mkdir(exist_ok=True, parents=True)

    # (A) Criar DB BLAST em pasta controlada
    blastdb_dir = output_dir / "_blastdb"
    blastdb_dir.mkdir(parents=True, exist_ok=True)
    db_prefix = blastdb_dir / "sequences_db"

    for old in blastdb_dir.glob("sequences_db.n*"):
        try:
            old.unlink()
        except Exception:
            pass

    print(f"[INFO] Criando banco BLAST em: {db_prefix}")
    subprocess.run(
        ["makeblastdb", "-in", str(frag_fasta), "-dbtype", "nucl", "-out", str(db_prefix)],
        check=True
    )

    # (B) Ler entrada
    print(f"[INFO] Lendo fragmentos de entrada...")
    seqs_dict = {record.id: record for record in SeqIO.parse(str(frag_fasta), "fasta")}

    # (C) Rodar por gene em paralelo
    jobs = [(gene, refs) for gene, refs in biblioteca_ref_genes.items() if refs]
    print(f"[INFO] Genes para processar: {len(jobs)}")

    with ProcessPoolExecutor(max_workers=threads) as ex:
        futures = {}
        for gene, lista_refs in jobs:
            print(f"[🧬] Iniciando gene: {gene} ({len(lista_refs)} refs)")
            fut = ex.submit(
                processo_blast_gene,
                gene,
                lista_refs,
                db_prefix,
                seqs_dict,
                output_dir,
                min_identity,
                min_length,
                strong_identity,
            )
            futures[fut] = gene

        for fut in as_completed(futures):
            gene = futures[fut]
            fut.result()  # levanta exceções aqui
            print(f"[✓] Terminou gene: {gene}")

    print("[✓] BLAST multi-ref finalizado (por gene).")
    
def unir_fragmentos_gene_dict(extraidos, min_length=400):
    """
    Une fragmentos de genes por indivíduo (target_id) com '-------' e aplica filtro de tamanho mínimo.
    """
    from collections import defaultdict
    from Bio.Seq import Seq

    unidos = defaultdict(list)

    for gene, hits in extraidos.items():
        por_individuo = defaultdict(list)
        for target_id, seq in hits:
            por_individuo[target_id].append(seq)

        for target_id, fragmentos in por_individuo.items():
            if len(fragmentos) == 1:
                seq_final = fragmentos[0]
            else:
                fragmentos.sort(key=lambda s: -len(s))  # maior primeiro
                seq_final = Seq("---------".join(str(frag) for frag in fragmentos))

            # ⛔ Aplica filtro final de tamanho real
            if len(seq_final) >= min_length:
                unidos[gene].append((target_id, seq_final))

    return unidos
        
def salvar_genes_extraidos_por_gene(gene_dict, output_dir):
    """
    Salva os genes extraídos em arquivos FASTA separados por gene, mantendo os cabeçalhos originais.
    """
    print("\n[✓] Salvando arquivos FASTA por gene (formato compatível com Pynnotate)...")
    os.makedirs(output_dir, exist_ok=True)

    for gene, entradas in gene_dict.items():
        gene_path = os.path.join(output_dir, f"{gene}.fasta")
        registros = []
        for header_id, seq, _ in entradas:  # header_id é o cabeçalho original do fasta
            registros.append(SeqRecord(Seq(seq), id=header_id, description=""))
        with open(gene_path, "w") as f_out:
            SeqIO.write(registros, f_out, "fasta")
        print(f"  [✔] {gene}.fasta salvo com {len(registros)} sequência(s)")

if __name__ == "__main__":
    import argparse
    from pathlib import Path
    import tempfile
    from Bio import SeqIO
    from Bio.SeqRecord import SeqRecord

    parser = argparse.ArgumentParser(description="Padroniza e extrai genes de genomas mitocondriais")

    parser.add_argument("--map_unverified", action="store_true",
                        help="Ativa modo de mapeamento de genomas não anotados")

    parser.add_argument("--map_method", choices=["blast", "mafft", "multiblast"], default="blast",
                        help="Método de mapeamento")

    parser.add_argument("--input", required=True,
                        help="No modo --map_unverified: arquivo .fasta (genomas/contigs). "
                             "Sem --map_unverified: pasta com arquivos *.fasta por gene.")

    parser.add_argument("--reference_genome", required=True,
                        help="No modo --map_unverified: pasta ou arquivo .gb/.gbk (refs). "
                             "Sem --map_unverified: arquivo .gb/.gbk anotado (ref única).")

    parser.add_argument("--output", required=True,
                        help="Pasta de saída")

    parser.add_argument("--threads", type=int, default=2,
                        help="Número de processos para paralelização")

    parser.add_argument("--log", default="logs",
                        help="Pasta para salvar arquivos de log")

    parser.add_argument("--min_identity", type=float, default=0.75,
                        help="Identidade mínima (default = 0.75)")

    parser.add_argument("--min_length", type=int, default=400,
                        help="Comprimento mínimo (default = 400)")

    parser.add_argument("--strong_identity", type=float, default=0.85,
                        help="Identidade forte (default = 0.85)")

    parser.add_argument("--min_ref_coverage", type=float, default=0.25,
                        help="Cobertura mínima do gene de referência (default = 0.25)")

    args = parser.parse_args()
    
    # =========================
    # MODO 1: MAPEAR GENOMAS BRUTOS
    # =========================
    if args.map_unverified:
    
        if args.map_method == "multiblast":
            print("[INFO] Lendo múltiplos genomas de referência para montar biblioteca...")
            ref_path = Path(args.reference_genome)
            if ref_path.is_dir():
                arquivos_gb = list(ref_path.glob("*.gb")) + list(ref_path.glob("*.gbk"))
            else:
                arquivos_gb = [ref_path]
    
            print(f"[INFO] Carregando {len(arquivos_gb)} arquivos de genomas de referência...")
            biblioteca = construir_biblioteca_multireferencia(arquivos_gb)
            print(f"[✓] Biblioteca montada com {len(biblioteca)} genes.")
    
            mapear_genes_com_blast_multiref(
                frag_fasta=args.input,
                biblioteca_ref_genes=biblioteca,
                output_dir=Path(args.output),
                threads=args.threads,
                min_identity=args.min_identity,
                min_length=args.min_length,
                strong_identity=args.strong_identity,
                min_ref_coverage=args.min_ref_coverage
            )
    
            print("\n[🧭] Padronizando orientação usando GenBank de referência...")
            
            ref_path = Path(args.reference_genome)
            if ref_path.is_dir():
                print("[AVISO] reference_genome é uma pasta; pulando padronização por GenBank único.")
            else:
                rodar_em_pasta(
                    input_dir=args.output,
                    reference_genome=str(ref_path),
                    pasta_saida=args.output,
                    log_dir=args.log,
                    threads=args.threads
                )
    
        elif args.map_method == "mafft":
            print("[INFO] Modo map_unverified + mafft")
            mapear_genes_com_mafft(args.input, args.reference_genome, args.output, args.log)
    
            print("\n[🧭] Padronizando orientação usando GenBank de referência...")
            rodar_em_pasta(args.output, args.reference_genome, args.output, args.log, args.threads)
    
        elif args.map_method == "blast":
            print("[INFO] Modo map_unverified + blast (queries do GenBank de referência)")
            ref_record = SeqIO.read(args.reference_genome, "genbank")
            genes_extraidos = extrair_genes_da_referencia(ref_record)
            if not genes_extraidos:
                raise ValueError("Nenhum gene pôde ser extraído da referência fornecida.")
    
            with tempfile.TemporaryDirectory() as tmpdir:
                genes_fasta_path = Path(tmpdir) / "genes_ref.fasta"
                registros = [SeqRecord(seq, id=gene, description="") for gene, seq in genes_extraidos.items()]
                SeqIO.write(registros, genes_fasta_path, "fasta")
    
                mapear_genes_com_blast(
                    frag_fasta=args.input,
                    genes_ref_fasta=str(genes_fasta_path),
                    output_dir=args.output,
                    min_identity=args.min_identity,
                    min_length=args.min_length
                )
    
            print("\n[🧭] Padronizando orientação usando GenBank de referência...")
            rodar_em_pasta(args.output, args.reference_genome, args.output, args.log, args.threads)
    
        else:
            raise ValueError(f"Método inválido: {args.map_method}")
    
    # =========================
    # MODO 2: SÓ CHECAGEM/PADRONIZAÇÃO EM PASTA (sem map_unverified)
    # =========================
    else:
        print("[INFO] Modo: padronizar orientação em uma pasta de FASTAs já extraídos")
        rodar_em_pasta(
            input_dir=args.input,
            reference_genome=args.reference_genome,
            pasta_saida=args.output,
            log_dir=args.log,
            threads=args.threads
        )
        print("[✓] Finalizado (padronização por referência).")
    
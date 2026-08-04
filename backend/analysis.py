from Bio.Seq import Seq
import re
from typing import List, Dict, Tuple, Optional


def clean_sequence(seq: str) -> str:
    seq = re.sub(r'[^ACGTacgt]', '', seq)
    return seq.upper()


def validate_sequence(seq: str) -> Tuple[bool, str]:
    if not seq:
        return False, "La séquence est vide."
    invalid = set(seq) - set("ATGC")
    if invalid:
        return False, f"Caractères invalides détectés : {', '.join(sorted(invalid))}"
    if len(seq) < 9:
        return False, "La séquence est trop courte (minimum 9 nucléotides)."
    return True, "OK"


def find_orfs(sequence: str) -> List[Dict]:
    seq_obj = Seq(sequence)
    complement = str(seq_obj.reverse_complement())
    stop_codons = {"TAA", "TAG", "TGA"}
    orfs = []

    def search_in_strand(strand_seq: str, strand_label: str):
        length = len(strand_seq)
        for frame in range(3):
            i = frame
            while i + 3 <= length:
                codon = strand_seq[i:i+3]
                if codon == "ATG":
                    start_pos = i
                    j = i + 3
                    while j + 3 <= length:
                        stop_codon = strand_seq[j:j+3]
                        if stop_codon in stop_codons:
                            orf_seq = strand_seq[start_pos:j+3]
                            if strand_label == "sens":
                                real_start = start_pos + 1
                                real_end   = j + 3
                            else:
                                real_start = length - (j + 3) + 1
                                real_end   = length - start_pos
                            nb_codons = (len(orf_seq) - 3) // 3
                            orfs.append({
                                "strand":         strand_label,
                                "frame":          frame + 1,
                                "start":          real_start,
                                "end":            real_end,
                                "length":         len(orf_seq),
                                "nb_codons":      nb_codons,
                                "codon_stop":     stop_codon,
                                "nucleotide_seq": orf_seq,
                            })
                            break
                        j += 3
                i += 3

    search_in_strand(sequence, "sens")
    search_in_strand(complement, "antisens")
    orfs.sort(key=lambda x: x["length"], reverse=True)
    return orfs


def find_best_orf(orfs: List[Dict]) -> Optional[Dict]:
    if not orfs:
        return None
    return orfs[0]


def find_promoter(sequence: str) -> List[Dict]:
    results = []
    box35_patterns = [
        r'[TC][TC]G[AG]C[AT]', r'T[TC]GA[CG][AT]', r'TTGACA',
        r'TTGAC[AT]', r'T[TC]GACA',
    ]
    box10_patterns = [
        r'TATAAT', r'TA[TC]AAT', r'TAT[AG]AT', r'TATAA[TC]', r'[TC]ATAAT',
    ]
    for p35 in box35_patterns:
        for m35 in re.finditer(p35, sequence):
            pos35 = m35.start()
            search_start = pos35 + len(m35.group()) + 14
            search_end   = pos35 + len(m35.group()) + 22
            region = sequence[search_start:min(search_end, len(sequence))]
            for p10 in box10_patterns:
                for m10 in re.finditer(p10, region):
                    pos10 = search_start + m10.start()
                    spacer_len = pos10 - (pos35 + len(m35.group()))
                    results.append({
                        "type": "Promoteur bactérien",
                        "box_35": {"sequence": m35.group(), "position": pos35 + 1},
                        "box_10": {"sequence": m10.group(), "position": pos10 + 1},
                        "spacer_length": spacer_len,
                        "description": (
                            f"Box -35 '{m35.group()}' en position {pos35+1}, "
                            f"Box -10 '{m10.group()}' en position {pos10+1}, "
                            f"espaceur de {spacer_len} nt"
                        )
                    })
    seen = set()
    unique = []
    for r in results:
        key = r["box_35"]["position"]
        if key not in seen:
            seen.add(key)
            unique.append(r)
    return unique


def find_terminator(sequence: str) -> List[Dict]:
    results = []
    for stem_len in range(4, 13):
        for i in range(len(sequence) - 2 * stem_len - 3):
            stem1 = sequence[i:i + stem_len]
            for loop_len in range(3, 9):
                j = i + stem_len + loop_len
                if j + stem_len > len(sequence):
                    break
                stem2 = sequence[j:j + stem_len]
                if stem2 == str(Seq(stem1).reverse_complement()):
                    after_hairpin = sequence[j + stem_len: j + stem_len + 15]
                    polyt_match = re.search(r'T{4,}', after_hairpin)
                    if polyt_match:
                        hairpin_start = i + 1
                        hairpin_end   = j + stem_len
                        polyt_start   = j + stem_len + polyt_match.start() + 1
                        polyt_end     = j + stem_len + polyt_match.end()
                        results.append({
                            "type": "Terminateur rho-indépendant",
                            "hairpin": {
                                "start": hairpin_start, "end": hairpin_end,
                                "stem1": stem1, "loop": sequence[i + stem_len: j],
                                "stem2": stem2, "stem_length": stem_len, "loop_length": loop_len,
                            },
                            "poly_t": {
                                "sequence": polyt_match.group(),
                                "start": polyt_start, "end": polyt_end,
                            },
                            "description": (
                                f"Épingle à cheveux (tige {stem_len} pb, boucle {loop_len} nt) "
                                f"pos {hairpin_start}-{hairpin_end}, "
                                f"poly-T '{polyt_match.group()}' pos {polyt_start}-{polyt_end}"
                            )
                        })
    seen = set()
    unique = []
    for r in results:
        key = r["hairpin"]["start"]
        if key not in seen:
            seen.add(key)
            unique.append(r)
    return unique


def find_shine_dalgarno(sequence: str, orfs: List[Dict]) -> List[Dict]:
    results = []
    sd_patterns = [
        r'AGGAGG', r'AGGA[GC]G', r'AGG[AT]GG',
        r'AAGGAG', r'AGGAG', r'GGAGG', r'AGGA', r'GAGG',
    ]
    atg_positions = {orf["start"] for orf in orfs if orf["strand"] == "sens"}
    for sd_pat in sd_patterns:
        for m in re.finditer(sd_pat, sequence):
            sd_end = m.end()
            for dist in range(5, 13):
                atg_pos_0 = sd_end + dist
                if atg_pos_0 + 3 > len(sequence):
                    break
                if sequence[atg_pos_0: atg_pos_0 + 3] == "ATG":
                    atg_pos_1 = atg_pos_0 + 1
                    results.append({
                        "type": "Shine-Dalgarno",
                        "sd_sequence": m.group(),
                        "sd_start":    m.start() + 1,
                        "sd_end":      sd_end,
                        "atg_position": atg_pos_1,
                        "distance":    dist,
                        "in_known_orf": atg_pos_1 in atg_positions,
                        "description": (
                            f"Motif '{m.group()}' pos {m.start()+1}-{sd_end}, "
                            f"ATG à {dist} nt (position {atg_pos_1})"
                        )
                    })
    seen = set()
    unique = []
    for r in results:
        key = r["sd_start"]
        if key not in seen:
            seen.add(key)
            unique.append(r)
    unique.sort(key=lambda x: x["sd_start"])
    return unique


def read_codons_all_frames(sequence: str) -> Dict:
    complement  = str(Seq(sequence).reverse_complement())
    stop_codons = {"TAA", "TAG", "TGA"}

    def decode_strand(strand_seq: str, strand_label: str) -> List[Dict]:
        frames_result = []
        length = len(strand_seq)
        for frame_offset in range(3):
            nts = []
            codon_num = 1
            i = frame_offset
            for k in range(frame_offset):
                nts.append({
                    "nt": strand_seq[k],
                    "pos": k + 1 if strand_label == "sens" else length - k,
                    "kind": "offset", "index_in_codon": k,
                    "codon_num": 0, "codon_seq": "",
                })
            while i + 3 <= length:
                triplet = strand_seq[i:i+3]
                kind = "start" if triplet == "ATG" else ("stop" if triplet in stop_codons else "other")
                for k in range(3):
                    pos = (i + k + 1) if strand_label == "sens" else (length - i - k)
                    nts.append({
                        "nt": strand_seq[i+k], "pos": pos,
                        "kind": kind, "index_in_codon": k,
                        "codon_num": codon_num, "codon_seq": triplet,
                    })
                codon_num += 1
                i += 3
            while i < length:
                pos = (i + 1) if strand_label == "sens" else (length - i)
                nts.append({
                    "nt": strand_seq[i], "pos": pos,
                    "kind": "remainder", "index_in_codon": 0,
                    "codon_num": 0, "codon_seq": "",
                })
                i += 1
            frames_result.append({
                "frame":     frame_offset + 1,
                "offset":    frame_offset,
                "nts":       nts,
                "nb_codons": codon_num - 1,
                "nb_start":  sum(1 for n in nts if n["kind"] == "start" and n["index_in_codon"] == 0),
                "nb_stop":   sum(1 for n in nts if n["kind"] == "stop"  and n["index_in_codon"] == 0),
            })
        return frames_result

    return {
        "sequence": sequence,
        "length":   len(sequence),
        "sens":     decode_strand(sequence,   "sens"),
        "antisens": decode_strand(complement, "antisens"),
    }


def analyze_sequence(raw_sequence: str) -> Dict:
    sequence = clean_sequence(raw_sequence)
    valid, message = validate_sequence(sequence)
    if not valid:
        return {"error": message}

    orfs         = find_orfs(sequence)
    best_orf     = find_best_orf(orfs)
    codon_frames = read_codons_all_frames(sequence)
    promoters    = find_promoter(sequence)
    terminators  = find_terminator(sequence)
    sd_sites     = find_shine_dalgarno(sequence, orfs)

    return {
        "sequence_length":  len(sequence),
        "sequence_preview": sequence[:60] + ("..." if len(sequence) > 60 else ""),
        "orfs":             orfs,
        "best_orf":         best_orf,
        "codon_frames":     codon_frames,
        "motifs": {
            "promoters":      promoters,
            "terminators":    terminators,
            "shine_dalgarno": sd_sites,
        },
        "summary": {
            "total_orfs":        len(orfs),
            "sens_orfs":         sum(1 for o in orfs if o["strand"] == "sens"),
            "antisens_orfs":     sum(1 for o in orfs if o["strand"] == "antisens"),
            "promoters_found":   len(promoters),
            "terminators_found": len(terminators),
            "sd_found":          len(sd_sites),
            "best_orf_nt":       best_orf["length"] if best_orf else 0,
        }
    }

import io
import math
import re
from typing import Tuple, Optional, List

import streamlit as st

# -------------------------------
# BDNT / Reflective Arithmetic Core
# -------------------------------

# Encoding A,T,C,G -> 0,1,2,3 (matches examples in your paper)
DIGIT = {"A": 0, "T": 1, "C": 2, "G": 3}
REV_DIGIT = {v: k for k, v in DIGIT.items()}

# Biochemical complement (fixed-point-free involution on pairs AT / CG)
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}

def clean_seq(s: str) -> str:
    """Uppercase and keep only A/T/C/G/N; remove spaces and digits, etc."""
    s = s.upper()
    s = re.sub(r"[^ATCGN]", "", s)
    return s

def parse_fasta_or_plain(text: str) -> str:
    """Parse FASTA or plain sequence (single sequence)."""
    lines = text.strip().splitlines()
    if not lines:
        return ""
    if lines[0].startswith(">"):
        seq = "".join([clean_seq(line) for line in lines[1:]])
    else:
        seq = clean_seq("".join(lines))
    return seq

def reverse_complement(seq: str) -> str:
    return "".join(COMP.get(b, "N") for b in reversed(seq))

def encode_base4(seq: str) -> List[int]:
    """Map A/T/C/G to 0/1/2/3. N -> 0 (neutral) for arithmetic; track Ns separately for QC."""
    return [DIGIT.get(b, 0) for b in seq]

def base4_eval(digits: List[int]) -> int:
    """Evaluate a base-4 vector as an integer using least-significant digit at index 0:
       value = sum(d_i * 4^i). We use the *left-to-right as most-significant* convention by reversing."""
    # Treat first sequence character as most-significant (human-readable).
    # Convert to little-endian for evaluation.
    little = list(reversed(digits))
    val = 0
    pow4 = 1
    for d in little:
        val += d * pow4
        pow4 *= 4
    return val

def is_palindrome_in_base(n: int, base: int = 10) -> bool:
    if n < 0:
        return False
    if base == 10:
        s = str(n)
    else:
        s = ""
        x = n
        if x == 0:
            s = "0"
        while x > 0:
            s = str(x % base) + s
            x //= base
    return s == s[::-1]

def reflective_product(seq: str) -> Tuple[int, int, bool, bool]:
    """
    Compute BDNT reflective product R = E(x) * E(M(C(x))).
    Return: (R10, R4, pal10, pal4) where pal10 and pal4 are palindromicity flags in base-10 and base-4.
    """
    x = encode_base4(seq)
    rc = reverse_complement(seq)
    mrc = rc  # mirror of complement == reverse complement
    y = encode_base4(mrc)

    Ex = base4_eval(x)
    Ey = base4_eval(y)
    R = Ex * Ey

    pal10 = is_palindrome_in_base(R, 10)
    pal4  = is_palindrome_in_base(R, 4)
    return R, R, pal10, pal4  # returning same integer; bases differ in the check

def reflective_deviation_index(seq: str) -> float:
    """
    An interpretable symmetry-break score in [0,1], higher = worse.
    RDI = 1 - (mirror-complement match ratio).
    """
    if not seq:
        return 1.0
    rc = reverse_complement(seq)
    n = min(len(seq), len(rc))
    if n == 0:
        return 1.0
    matches = sum(1 for i in range(n) if seq[i] == rc[i])
    return 1.0 - (matches / n)

# -------------------------------
# QC metrics
# -------------------------------

def shannon_entropy(seq: str) -> float:
    from collections import Counter
    if not seq:
        return 0.0
    counts = Counter([b for b in seq if b in "ATCG"])
    total = sum(counts.values())
    if total == 0:
        return 0.0
    H = 0.0
    for c in counts.values():
        p = c / total
        H -= p * math.log2(p)
    # Max entropy for A/T/C/G uniform is 2 bits
    return H  # in bits

def longest_homopolymer(seq: str) -> int:
    if not seq:
        return 0
    best = 1
    run = 1
    for i in range(1, len(seq)):
        if seq[i] == seq[i-1]:
            run += 1
            best = max(best, run)
        else:
            run = 1
    return best

def base_composition(seq: str) -> dict:
    total = len(seq)
    A = seq.count("A")
    T = seq.count("T")
    C = seq.count("C")
    G = seq.count("G")
    N = seq.count("N")
    gc = (G + C) / total * 100 if total else 0.0
    return {
        "length": total,
        "A%": (A/total*100) if total else 0.0,
        "T%": (T/total*100) if total else 0.0,
        "C%": (C/total*100) if total else 0.0,
        "G%": (G/total*100) if total else 0.0,
        "GC%": gc,
        "N%": (N/total*100) if total else 0.0
    }

# -------------------------------
# FASTQ parsing (optional, for quality scores)
# -------------------------------

def parse_fastq_mean_q_and_q30(file_bytes: bytes) -> Tuple[Optional[float], Optional[float]]:
    """
    Minimal FASTQ parser: compute mean Phred and fraction of bases with Q>=30 across all reads.
    Supports standard Sanger Phred+33.
    """
    try:
        text = file_bytes.decode("utf-8", errors="ignore")
        lines = text.splitlines()
        if len(lines) < 4:
            return None, None
        total_q = 0
        total_bases = 0
        total_q30 = 0
        i = 0
        while i + 3 < len(lines):
            if not lines[i].startswith("@"):
                # try sliding until header
                i += 1
                continue
            seq = lines[i+1].strip()
            plus = lines[i+2]
            qual = lines[i+3].strip()
            if len(seq) == len(qual):
                for ch in qual:
                    q = ord(ch) - 33
                    total_q += q
                    total_bases += 1
                    if q >= 30:
                        total_q30 += 1
                i += 4
            else:
                i += 1
        if total_bases == 0:
            return None, None
        mean_q = total_q / total_bases
        frac_q30 = total_q30 / total_bases
        return mean_q, frac_q30
    except Exception:
        return None, None

# -------------------------------
# Heuristic “Possible Genetic Issue” flag (non-diagnostic!)
# -------------------------------

def heuristic_issue_flag(rdi: float, pal10: bool, pal4: bool, qc: dict, mean_q: Optional[float], frac_q30: Optional[float]) -> Tuple[bool, List[str]]:
    """
    NON-MEDICAL heuristic:
    - Flag if strong symmetry break (RDI >= 0.3) OR both pal flags false,
      AND quality is poor (GC% out of 30-70 OR N% > 5% OR longest homopolymer >= 10 OR (FASTQ mean Q<20 or %Q30<0.8 when available)).
    """
    reasons = []
    strong_sym_break = (rdi >= 0.30) or (not pal10 and not pal4)
    if strong_sym_break:
        reasons.append("Reflective symmetry strongly broken")

    if qc["GC%"] < 30 or qc["GC%"] > 70:
        reasons.append(f"Unusual GC% ({qc['GC%']:.1f}%)")
    if qc["N%"] > 5:
        reasons.append(f"High N% ({qc['N%']:.1f}%)")
    if longest_homopolymer is not None and qc.get("longest_homopolymer", 1) >= 10:
        reasons.append(f"Long homopolymer (≥10)")
    if mean_q is not None and mean_q < 20:
        reasons.append(f"Low mean Q ({mean_q:.1f})")
    if frac_q30 is not None and frac_q30 < 0.80:
        reasons.append(f"Low %≥Q30 ({frac_q30*100:.1f}%)")

    # Flag only if we had a strong symmetry break AND at least one quality concern
    flag = strong_sym_break and any(reasons[1:])  # any QC reason present
    return flag, reasons

# -------------------------------
# Streamlit UI
# -------------------------------

st.set_page_config(page_title="Brahmam DNA Reflective Checker", layout="centered")
st.title("🧬 Brahmam DNA Reflective Checker (BDNT) — Non-diagnostic QC & Symmetry")

st.markdown(
    """
This tool verifies **Reflective Equilibrium (RE)** from the *Brahmam DNA Number Theorem* and reports DNA quality metrics.
It **does not** diagnose diseases. Use laboratory/clinical pipelines for medical decisions.
"""
)

with st.expander("Input options", expanded=True):
    seq_input_mode = st.radio("How will you provide DNA?", ["Paste sequence / FASTA", "Upload FASTA/FASTA.gz"], index=0)
    seq_text = ""
    uploaded_fasta = None
    if seq_input_mode == "Paste sequence / FASTA":
        seq_text = st.text_area("Paste DNA sequence or FASTA here (A/T/C/G/N only; multi-line allowed):", height=150)
    else:
        uploaded_fasta = st.file_uploader("Upload FASTA", type=["fa", "fasta", "fas", "txt", "gz", "fna"])

    fastq_file = st.file_uploader("Optional: upload matching FASTQ for quality metrics", type=["fastq", "fq", "fastq.gz"])

    run_btn = st.button("Run analysis")

if run_btn:
    # Read sequence
    if seq_input_mode == "Paste sequence / FASTA":
        seq = parse_fasta_or_plain(seq_text)
    else:
        if uploaded_fasta is None:
            st.error("Please upload a FASTA or paste a sequence.")
            st.stop()
        data = uploaded_fasta.read()
        try:
            text = data.decode("utf-8", errors="ignore")
        except Exception:
            text = ""
        seq = parse_fasta_or_plain(text)

    if not seq:
        st.error("No valid A/T/C/G/N characters found.")
        st.stop()

    # Core BDNT checks
    R10, R4, pal10, pal4 = reflective_product(seq)
    rdi = reflective_deviation_index(seq)

    # QC metrics
    comp = base_composition(seq)
    comp["entropy_bits"] = shannon_entropy(seq)
    comp["longest_homopolymer"] = longest_homopolymer(seq)

    mean_q = None
    frac_q30 = None
    if fastq_file is not None:
        mean_q, frac_q30 = parse_fastq_mean_q_and_q30(fastq_file.read())

    # Heuristic non-diagnostic flag
    flag, reasons = heuristic_issue_flag(
        rdi, pal10, pal4, comp, mean_q, frac_q30
    )

    # ---------------- UI output ----------------
    st.subheader("Results")

    cols = st.columns(2)
    with cols[0]:
        st.metric("Length (bp)", f"{comp['length']}")
        st.metric("GC%", f"{comp['GC%']:.2f}")
        st.metric("N%", f"{comp['N%']:.2f}")
        st.metric("Shannon entropy (bits, ATCG only)", f"{comp['entropy_bits']:.3f}")
        st.metric("Longest homopolymer", f"{comp['longest_homopolymer']}")

    with cols[1]:
        st.metric("Reflective Equilibrium (base-10)", "PASS ✅" if pal10 else "FAIL ❌")
        st.metric("Reflective Equilibrium (base-4)", "PASS ✅" if pal4 else "FAIL ❌")
        st.metric("Reflective Deviation Index (0 good → 1 bad)", f"{rdi:.3f}")
        if mean_q is not None:
            st.metric("Mean Phred Q", f"{mean_q:.2f}")
        if frac_q30 is not None:
            st.metric("% bases ≥ Q30", f"{frac_q30*100:.2f}%")

    st.divider()

    if flag:
        st.error("Possible genetic issue suspected (non-diagnostic)")
        if reasons:
            st.write("Why we flagged:")
            for r in reasons:
                st.write(f"• {r}")
        st.caption("This is a heuristic integrity/QC alert — **not** medical advice.")
    else:
        st.success("No integrity/QC red flags based on symmetry and quality thresholds.")
        st.caption("Still **not** a medical clearance. Use validated clinical pipelines for disease testing.")

    st.divider()
    with st.expander("Details: Reflective product & palindromicity"):
        st.write(f"Reflective product R = E(x) × E(M(C(x)))")
        st.write(f"R (decimal) = {R10}")
        st.write(f"Palindrome in base-10? {'Yes' if pal10 else 'No'}")
        # For base-4 representation (short sequences only)
        if comp["length"] <= 128:  # avoid huge strings
            # build base-4 string of R
            def to_base(n, b):
                if n == 0: return "0"
                s = ""
                while n:
                    s = str(n % b) + s
                    n //= b
                return s
            st.write(f"R (base-4) = {to_base(R4, 4)}")
            st.write(f"Palindrome in base-4? {'Yes' if pal4 else 'No'}")

    st.caption("BDNT checks follow your quaternary encoding and mirror–complement arithmetic.")

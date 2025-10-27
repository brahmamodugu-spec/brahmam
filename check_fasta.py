def read_fasta(path):
    header = None
    seq_parts = []
    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if not line: 
                continue
            if line.startswith(">"):
                header = line[1:]
            else:
                seq_parts.append(line.upper())
    seq = "".join(seq_parts)
    return header, seq

header, seq = read_fasta("brca1.fasta")

valid = set("ACGTN")
bad = sorted(set(ch for ch in seq if ch not in valid))

print("Header:", header)
print("Length:", len(seq))
print("First 60:", seq[:60])
print("Invalid chars:", bad)

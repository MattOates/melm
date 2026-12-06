import random, sys
rng = random.Random(20261206)
# Disordered-like filler: composition of a typical disordered region
FILL = "SSSSPPPPEEEKKKGGAAQQTTDDNNRRL"
def filler(n): return "".join(rng.choice(FILL) for _ in range(n))
def mutate(unit, rate=0.1):
    return "".join(rng.choice(FILL) if rng.random() < rate else c for c in unit)
A = "YSPTSPS"            # period 7, CTD-like
B = "DPFGSAKSDEE"        # period 11, DPF-like
C = "KPAFSFGAK"          # period 9, FG-like
def indel(unit, rate=0.1):
    """Substitutions plus an insertion or deletion of 1-3 residues"""
    u = list(mutate(unit, rate))
    k = rng.randint(1, 3)
    i = rng.randrange(len(u))
    if rng.random() < 0.5:
        u[i:i] = list(filler(k))
    else:
        del u[i:i + k]
    return "".join(u)
def block(unit, n): return "".join(mutate(unit) for _ in range(n))
proteins = {
    # 1. blocks with linkers: A B A B
    "SYN1_BLOCKS": filler(80) + block(A, 7) + filler(30) + block(B, 6) + filler(25) + block(A, 6) + filler(25) + block(B, 6) + filler(80),
    # 2. blocks directly adjacent: A then B then C, no linkers
    "SYN2_ADJACENT": filler(80) + block(A, 8) + block(B, 7) + block(C, 8) + filler(80),
    # 3. units alternating: (A B) x 8, a super-unit of 18
    "SYN3_ALTERNATING": filler(80) + "".join(mutate(A) + mutate(B) for _ in range(8)) + filler(80),
    # 4. A blocks separated by B blocks of different length, plus a far A block
    "SYN4_NESTED": filler(60) + block(A, 5) + block(B, 4) + block(A, 5) + filler(150) + block(A, 6) + filler(60),
    # 5. same-length unit subtypes alternating: (A A') x 6, A' = YKPEKPE
    "SYN5_SUBTYPES": filler(80) + "".join(mutate(A, 0.05) + mutate("YKPEKPE", 0.05) for _ in range(6)) + filler(80),
    # 6. same-length subtypes in an irregular order: A A A B A B A A B B A B B A
    "SYN6_MIXED": filler(80) + "".join(mutate(A if t == "a" else "YKPEKPE", 0.05) for t in "aaababaabbabba") + filler(80),
    # 7. different-length units in an irregular order: A(7) and B(11)
    "SYN7_MIXED_LENGTHS": filler(80) + "".join(mutate(A if t == "a" else B, 0.05) for t in "aaababaabbabba") + filler(80),
    # 8. units with indels of 1-3 residues: lengths vary 8-14 around 11
    "SYN8_INDELS": filler(80) + "".join(indel("DPFKSAEPLTG") for _ in range(9)) + filler(80),
    # 9. a motif array: DPF at variable spacing (5-40) in random filler
    "SYN9_MOTIF_ARRAY": filler(80) + "".join("DPF" + filler(rng.choice([3, 4, 9, 12, 15, 22, 35])) for _ in range(14)) + filler(80),
}
for name, seq in proteins.items():
    print(f">sp|{name}|{name}\n{seq}")

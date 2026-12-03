#pipeline/build_hmmer_profile.py

import os, glob, subprocess
import pyhmmer

# Inputs/outputs
SEED_DIR = "/path/to/spider_opsin/12_profileHMM/profile_fastas"                 # your CD-HIT outputs (*.c98.faa)
MSA_DIR  = "/path/to/spider_opsin/12_profileHMM/profile_fastas/MSA_AUTO"                       # alignments go here
HMM_DIR  = "/path/to/spider_opsin/12_profileHMM/profile_fastas/HMMR"                      # final HMMs go here
os.makedirs(MSA_DIR, exist_ok=True)
os.makedirs(HMM_DIR, exist_ok=True)

alphabet   = pyhmmer.easel.Alphabet.amino()
builder    = pyhmmer.plan7.Builder(alphabet)
background = pyhmmer.plan7.Background(alphabet)

def mafft_align(in_faa, out_fa):
    # E-INS-i is robust for GPCRs; seeds are small so runtime is fine
    cmd = ["mafft", "--auto",  in_faa]
    # ["mafft", "--maxiterate", "1000", "--genafpair", "--op", "1.53", "--ep", "0.123", in_faa]
    # ["mafft", "--localpair", "--maxiterate", "1000",  in_faa]
    # ["mafft", "--auto",  in_faa]
    with open(out_fa, "w") as out:
        subprocess.run(cmd, check=True, stdout=out, stderr=subprocess.DEVNULL)

def build_hmm_from_aln(aln_fa, name_bytes, out_hmm):
    # Load aligned FASTA → HMM → write .hmm
    with pyhmmer.easel.MSAFile(aln_fa, digital=True, alphabet=alphabet) as f:
        msa = f.read()
    msa.name = name_bytes
    hmm, _, _ = builder.build_msa(msa, background)
    with open(out_hmm, "wb") as profile_output:
        hmm.write(profile_output)

def main():
    #seed_files = sorted(glob.glob(os.path.join(SEED_DIR, "*.c98.faa")))
    seed_files = sorted(glob.glob(os.path.join(SEED_DIR, "*.fasta")))
    if not seed_files:
        raise SystemExit(f"No seed FASTAs found in {SEED_DIR}")

    for seed in seed_files:
        stem = os.path.splitext(os.path.basename(seed))[0]  # e.g., LWS_RH1.c98
        aln  = os.path.join(MSA_DIR,  f"{stem}.aln.fasta")
        hmm  = os.path.join(HMM_DIR,  f"{stem}.hmm")

        print(f"[+] Aligning {seed} → {aln}")
        mafft_align(seed, aln)

        print(f"[+] Building HMM {hmm}")
        build_hmm_from_aln(aln, name_bytes=stem.encode(), out_hmm=hmm)



    print("\nDone. HMMs in:", HMM_DIR)

if __name__ == "__main__":
    main()

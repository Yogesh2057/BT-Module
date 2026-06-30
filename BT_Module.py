def transcript_file(file : str):
    try:
        rna_transcript = ""
        sequence_id = ""
        with open(file, "r") as f:
            for line in f:
                if line.startswith(">"):
                    sequence_id += line[1:]
                else:
                    line = line.strip()
                    line = line.upper()

                    mapping = line.maketrans({
                        "A" : "T",
                        "T" : "A", 
                        "G" : "C", 
                        "C" : "G"
                    })

                    line = line.translate(mapping)
                    line = line.replace("T", "U")
                    rna_transcript += line

        with open("transcript_file.fasta", "w") as t:
            t.write(f">mRNA of {sequence_id}\n{rna_transcript}")

        return rna_transcript
    except FileNotFoundError:
        print(f"File not found at '{file}'")
        return None

def transcript_string(str : str) -> str:
    if len(str) == 0:
        print("NULL string cant be transcribed.")
        return None    
    str = str.upper()
    mapping = str.maketrans({
        "A" : "T",
        "T" : "A", 
        "G" : "C", 
        "C" : "G"
    })
    str = str.translate(mapping)
    str = str.replace("T", "U")

    return str

def complement_file(file : str):
    try:
        complement = ""
        with open(file, "r") as f:
            for line in f:
                line = line.strip()
                line = line.upper()
                mapping = line.maketrans({
                    "A" : "T",
                    "T" : "A", 
                    "G" : "C", 
                    "C" : "G"
                })
                line = line.translate(mapping)
                complement += line

        with open("complement_file.fasta", "w") as c:
            c.write(f">complement DNA sequence \n{complement}")

        return complement
    except FileNotFoundError:
        print(f"File not found at '{file}'")
        return None
    
def complement_string(str : str) -> str:
    if len(str) == 0:
        print("NULL string cant be converted to a complement.")
        return None    
    str = str.upper()
    mapping = str.maketrans({
        "A" : "T",
        "T" : "A", 
        "G" : "C", 
        "C" : "G"
    })
    str = str.translate(mapping)

    return str

def translate_file(file : str):
    codons = {
            "UUU": "F", "UUC": "F",
            "UUA": "L", "UUG": "L",
            "UCU": "S", "UCC": "S",
            "UCA": "S", "UCG": "S",
            "UAU": "Y", "UAC": "Y",
            "UAA": "STOP", "UAG": "STOP",
            "UGU": "C", "UGC": "C",
            "UGA": "STOP", "UGG": "W",

            "CUU": "L", "CUC": "L",
            "CUA": "L", "CUG": "L",
            "CCU": "P", "CCC": "P",
            "CCA": "P", "CCG": "P",
            "CAU": "H", "CAC": "H",
            "CAA": "Q", "CAG": "Q",
            "CGU": "R", "CGC": "R",
            "CGA": "R", "CGG": "R",

            "AUU": "I", "AUC": "I",
            "AUA": "I", "AUG": "M",
            "ACU": "T", "ACC": "T",
            "ACA": "T", "ACG": "T",
            "AAU": "N", "AAC": "N",
            "AAA": "K", "AAG": "K",
            "AGU": "S", "AGC": "S",
            "AGA": "R", "AGG": "R",

            "GUU": "V", "GUC": "V",
            "GUA": "V", "GUG": "V",
            "GCU": "A", "GCC": "A",
            "GCA": "A", "GCG": "A",
            "GAU": "D", "GAC": "D",
            "GAA": "E", "GAG": "E",
            "GGU": "G", "GGC": "G",
            "GGA": "G", "GGG": "G"
    }

    seq_id : str = ""
    dna_seq : str = ""
    proteins : list = []
    try:
        with open(file, "r") as f:
            for line in f:
                if line.startswith(">"):
                    seq_id += line[1:].split()[0]
                else:
                    line = line.strip()
                    line = line.upper()

                    for letter in line:
                        dna_seq += letter

                    if not line: 
                        continue

                dna_len = len(dna_seq)

                if dna_len < 3: 
                    print("DNA length should be more than 3 nucleotides")

                for i in range(0, 3):
                    current_pos = i

                    while current_pos < dna_len:
                        start_index = dna_seq.find("AUG", current_pos)

                        if start_index == -1:
                            print("No start codon found")
                            break

                        amino_acid_seq = ""
                        j = start_index
                        while j < dna_len:
                            segment = dna_seq[j : j + 3]
                            if len(segment) < 3:
                                break
                            amino_acid = codons.get(segment)

                            if amino_acid == 'STOP':
                                proteins.append(amino_acid_seq)
                                current_pos = j + 3
                                break
                            amino_acid_seq += amino_acid
                            j += 3
                        if current_pos <= start_index:
                            current_pos = start_index + 1

    except FileNotFoundError:
        print(f"File not found at {file}")
        return None
    except Exception as e:
        print(f"An error occured while reading the file as {e}")
        return None
    
    with open("Proteins.fasta", "w") as p:
        for protein_i in range(1, len(proteins) + 1):
            p.write(f">{protein_i}\n {proteins[protein_i - 1]}\n")
        p.close()
    
    print("The sequence has been fully analyzed")
    print(F"Sequence ID: {seq_id}")
    print(f"Total nucleotides analyzed: {dna_len}")
    print(F"Therefore theoretically {len(proteins)} proteins can be expressed by the sequence")
    return proteins

def gc_content(file_path: str) -> list:
    sequences = {}
    current_id = None
    try:
        with open(file_path, 'r') as f:
            for line in f:
                # 1. Clean the line
                line = line.strip()
                if not line:
                    continue
                    
                # 2. Identify the header line
                if line.startswith('>'):
                    # Sequence ID is the text after '>' up to the first space
                    # or the end of the line, keeping only the ID part.
                    current_id = line[1:].split()[0]
                    # Initialize a list to hold the sequence parts for this ID
                    sequences[current_id] = []
                    
                    # 3. Identify the sequence data line
                elif current_id is not None:
                    valid_bases = [c for c in line.upper() if c in 'ATGC']
                    if valid_bases:
                        sequences[current_id].append("".join(valid_bases))
            
        print("Analyzing the fasta file...")
        print("Calculating GC content...\n")
    
        percentage_gc = [] # Make a list to store the GC contents of all the genes in the file
            
        for seq_id, seq_parts in sequences.items():
            # Combine all parts into a single sequence string
            seq = "".join(seq_parts)
            total_bases = len(seq)
                
            if total_bases > 0:
                # Count 'G' and 'C' bases
                gc_count = seq.count('G') + seq.count('C')
                gc_percentage = (gc_count / total_bases) * 100
                percentage_gc.append(gc_percentage)
            else:
                gc_percentage = 0.00

            print(f"Accession Number : {seq_id}")
            print(f"Length of the gene/genome: {len(seq)}")
            print(f"GC content of the gene = {gc_percentage}\n")
        return gc_percentage
        
    except FileNotFoundError:
        print(f"Error: File not found at '{file_path}'")
        return None
    except Exception as e:
        print(f"An error occurred while reading the file: {e}")
        return None
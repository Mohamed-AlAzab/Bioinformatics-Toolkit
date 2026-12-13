COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
def complement(seq:str)->str:
    result = ""
    for c in seq:
        result+=COMPLEMENT[c]
    return result


def reverse_complement(seq:str)->str:
    compl = complement(seq)
    # compl = list(compl)
    # compl.reverse()
    # return "".join(compl)
    return compl[::-1]


def gc_content(seq:str)->float:
    count = 0
    for c in seq:
        # if c =='C' or c=='G':
        if c in 'CG':
            count+=1
    return count/len(seq)

def hydrogen_bonds(seq:str)->int:
    # (A–T = 2, C–G = 3);
    count = 0
    for c in seq:
        if c in 'AT':
            count+=2
        else:
            count+=3
    return count

def is_palindromic_site(seq:str)->bool:
    return seq == reverse_complement(seq)

def  find_sites(seq:str, site:str)->list[int]:
    positions = list()

    for i in range(len(seq)):

        j = 0
        while j<len(site) and i+j<len(seq) and site[j]==seq[i+j]:
            # check the next char
            j+=1
        
        if j==len(site):
            positions.append(i)

    return positions



if __name__ == "__main__":
    s = "ATGCGTTAGCGGCCATTGAATTCAAGCTTGGGGCCCGATATATTAGCGCGCGCGAATT"
    site = 'AAGCTT'
    print(find_sites(s,site))

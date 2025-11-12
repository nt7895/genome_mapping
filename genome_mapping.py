# Genome Mapping Algorithm

KMER_LENGTH = 15
MISMATCH = 2
MATCH_BONUS = 3
MISMATCH_PENALTY = -3
GAP_PENALTY = -2
THRESHOLD = 5

# Read reference genome data
def get_reference_genome():
    ref_genome = ""
    lines = []

    ref_f = open("reference_genome.fasta", "r")
    for l in ref_f:
        lines += [l.strip()]

    ref_genome = "".join(lines[1:])

    return ref_genome

# Read reads data
def get_reads():
    reads = []
    reads_f = open("with_error_paired_reads.fasta", "r")

    file_lines = []
    for l in reads_f:
        file_lines += [l.strip()]

    for i in range(1, len(file_lines),2):
        reads += [file_lines[i]]

    return reads

# Storing reference as strands of kmers
def create_kmer_table(reference):
    table = {}

    for i in range(len(reference) - KMER_LENGTH + 1):
        kmer = reference[i:i+KMER_LENGTH]

        if kmer in table:
            table[kmer] += [i]
        else:
            table[kmer] = [i]
    
    return table


READS = get_reads()
REFERENCE = get_reference_genome()
KMER_TABLE = create_kmer_table(REFERENCE)


def divide_reads():
    divided_reads = []
    one_split = []

    for i in range(len(READS)):
        read = READS[i]
        
        if len(read) < KMER_LENGTH * 3:
            continue
        else:
            end = KMER_LENGTH * 3
            one_split = []
            for j in range(0, end , KMER_LENGTH):
                one_split.append(read[j:j+KMER_LENGTH])
        divided_reads += [one_split]

    return divided_reads


DIVIDED_READS = divide_reads()


def calculate_score(x, y):
    if x == y:
        return MATCH_BONUS
    else:
        return MISMATCH_PENALTY


def find_max_score(sub, insert, delete):
    x = max(sub, insert, delete)

    if x == sub:
        return "S"
    elif x == insert:
        return "I"
    else:
        return "D"

def traceback_matrix(table, reference, read):
    i = len(table)-1
    j = len(table[0])-1
    current = table[i][j]
    path = ""

    while i > 0 and j > 0:
        mut = current[1]
        if mut == "S" or mut == "M":
            i = i-1
            j = j-1
        elif mut == "I":
            j = j-1
        elif mut == "D":
            i = i-1
        path = mut + path
        current = table[i][j]
        
    return path

def choose_max(sub, insert, delete, ref_char, read_char):
    max_value = max(sub, insert, delete)
    
    if max_value == sub:
        if ref_char == read_char:
            return max_value, "M"
        else:
            return max_value, "S"
    elif max_value == insert:
        return max_value, "I"
    else:
        return  max_value,"D"

# Needleman–Wunsch algorithm
def run_scoring_matrix(reference, read):
    table = [[(x * GAP_PENALTY, "") for x in range(len(read) + 1)]]
    
    for i in range(1, len(reference) + 1):
        row = [(i * GAP_PENALTY, "")]
        for j in range(1, len(read) + 1):
            substitution = table[i-1][j-1][0] + calculate_score(reference[i-1], read[j-1])
            insertion = row[j-1][0] + GAP_PENALTY
            deletion = table[i-1][j][0] + GAP_PENALTY
            max_value, mut = choose_max(substitution, insertion, deletion, reference[i-1], read[j-1])
            row += [(max_value, mut)]
        table += [row]

    return table 

def group_mutations(results_list):
    s = []
    i = []
    d = []
    
    for x in results_list:
        if x[1] == "S":
            s += [x]
        elif x[1] == "I":
            i += [x]
        elif x[1] == "D":
            d += [x]

    return (s, i, d)

def get_index(mutation):
    for i in range(2,len(mutation)):
        if mutation[i] == " ":
            return int(mutation[2:i])
    
    return -1

def filter(output):
    table = {}
    for x in output:
        if x not in table:
            table[x] = 0

    for x in output:
        table[x] += 1

    remaining = []
    for x in table:
        if table[x] >= THRESHOLD:
            remaining += [x]
    
    return remaining

def match_read_to_kmer(first, second, third):
    matched_kmer = ""
    unmatched_read_1 = ""
    unmatched_read_2 = ""
    matched_num = -1

    kmer_list = KMER_TABLE.keys()

    if first in kmer_list:
        matched_num = 1
        matched_kmer = first
        unmatched_read_1 = second
        unmatched_read_2 = third
    elif second in kmer_list:
        matched_num = 2
        matched_kmer = second
        unmatched_read_1 = first
        unmatched_read_2 = third
    elif third in kmer_list:
        matched_num = 3
        matched_kmer = third
        unmatched_read_1 = first
        unmatched_read_2 = second
    else:
        return "", "", "", matched_num
    
    return matched_kmer,unmatched_read_1, unmatched_read_2, matched_num

def compare_matched_kmer_to_read(read_list):
    matched_kmer, read1, read2, matched_num = match_read_to_kmer(read_list[0], read_list[1], read_list[2])
    if matched_kmer == "":
        return []
    indices = KMER_TABLE[matched_kmer]
    

    adjusted_indices1 = []
    pos = -1
    if matched_num == 1:
        adjusted_indices1 = [x + KMER_LENGTH for x in indices] # second segment start on reference
        adjusted_indices2 = [x + (KMER_LENGTH * 2) for x in indices] # third segment
    elif matched_num == 2:
        adjusted_indices1 = [x - KMER_LENGTH for x in indices] # first segment
        adjusted_indices2 = [x + KMER_LENGTH for x in indices]  # third segment
    elif matched_num == 3:
        adjusted_indices1 = [x - KMER_LENGTH for x in indices] # first segment
        adjusted_indices2 = [x - (KMER_LENGTH * 2) for x in indices] # second segment

    results = []

    for pos in adjusted_indices1:
        ref1 = REFERENCE[pos:pos+KMER_LENGTH]
        score_matrix_1 = run_scoring_matrix(ref1, read1)           
        result_string_1 = traceback_matrix(score_matrix_1, ref1, read1)
        for i in range(min(len(result_string_1), KMER_LENGTH)):
            if result_string_1[i] == "S":
                results += [">S" + str(pos + i) + " " + ref1[i] + " " + read1[i]]
            elif result_string_1[i] == "I":
                results += [">I" + str(pos + i) + " " + read1[i]]
            elif result_string_1[i] == "D":
                results += [">D" + str(pos + i) + " " + ref1[i]]
    
    for pos in adjusted_indices2:
        ref2 = REFERENCE[pos:pos+KMER_LENGTH]
        score_matrix_2 = run_scoring_matrix(ref2, read2)
        result_string_2 = traceback_matrix(score_matrix_2, ref2, read2)
        for i in range(min(len(result_string_2), KMER_LENGTH)):
            if result_string_2[i] == "S":
                results += [">S" + str(pos + i) + " " + ref2[i] + " " + read2[i]]
            elif result_string_2[i] == "I":
                results += [">I" + str(pos + i) + " " + read2[i]]
            elif result_string_2[i] == "D":
                results += [">D" + str(pos + i) + " " + ref2[i]]

    return results

def run_algorithm():
    output = []
    for i in range(len(DIVIDED_READS)):
        output += compare_matched_kmer_to_read(DIVIDED_READS[i])
    remaining = filter(output)
    sub_list, ins_list, del_list = group_mutations(remaining)

    final = sorted(sub_list, key=lambda x: get_index(x)) + sorted(ins_list, key=lambda x: get_index(x)) + sorted(del_list, key=lambda x: get_index(x))
    
    with open("mutations.txt", "w") as f:
        for i in range(len(final)):
            if i == len(final) - 1:
                f.write(final[i])
            else:
                f.write(final[i] + "\n")

# %%
run_algorithm()



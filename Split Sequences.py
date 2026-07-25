import pandas as pd
import matplotlib.pyplot as plt

namelist = []

def read_fasta(file_path):
    sequences = []
    names = []
    with open(file_path, 'r') as f:
        current_sequence = ''
        current_id = ''
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if current_sequence:
                    sequences.append(current_sequence)
                    names.append(current_id)
                current_id = line[1:].split('.')[0]
                current_sequence = ''
            else:
                current_sequence += line
        if current_sequence:
            sequences.append(current_sequence)
            names.append(current_id)
    return sequences, names

query_fasta_file = "C:/Users/crazy/OneDrive/Desktop/Anisha's python/sampleFASTA.txt"
all_sequences, all_names = read_fasta(query_fasta_file)
seqlist = []
id_list = []
for idx, sequence in enumerate(all_sequences):
    seqlist.append(sequence)
    id_list.append((idx + 1))
seqdict = dict(zip(id_list, seqlist))
startpositions = []
splits = []
splitlist = []

def split_rna_sequences(sequence_dict, window_size=22):
    split_sequences = {}
    for index, rna_sequence in sequence_dict.items():
        start = 0
        end = window_size
        sequence_length = len(rna_sequence)
        while end <= sequence_length:
            split_sequences[f"{index if index else 'X'}_{start + 1}:{end}"] = rna_sequence[start:end]
            startpositions.append(start + 1)
            splits.append(rna_sequence[start:end])
            start += 1
            end += 1
        splitlist.append(splits.copy())
    return split_sequences

split_sequences = split_rna_sequences(seqdict)

database = []
for key, value in split_sequences.items():
    database.append(f"{key}: {value}")

split = []
unique_id = []
sequences = []
trans_id = []

for i in database:
    split = i.split()
    for j in range(len(split)):
        if j % 2 == 0:
            unique_id.append(split[j])
        else:
            sequences.append(split[j])

for i in all_names:
    for j in unique_id:
        trans_id.append(i + j)
    if len(trans_id) == len(unique_id):
        break

# Counting bases and finding the split with the highest number of A, T, G, C
bases = []

def counting_bases(seq):
    max_count = 0
    max_sequence = ""
    for s in seq:
        nT, nG, nC, nA = 0, 0, 0, 0
        for i in s:
            if i == "T" or i == "t":
                nT += 1
            elif i == "G" or i == "g":
                nG += 1
            elif i == "C" or i == "c":
                nC += 1
            elif i == "A" or i == "a":
                nA += 1
        bases.append(f"{nT}T:{nG}G:{nC}C:{nA}A")
        
        # Check if this split sequence has the highest total count of A, T, G, C
        total_count = nT + nG + nC + nA
        if total_count > max_count:
            max_count = total_count
            max_sequence = s
    return bases, max_sequence, max_count

num, max_seq, max_count = counting_bases(sequences)

# Prepare DataFrame
data = {
    "Transcript ID": trans_id,
    "Sequences": sequences,
    "XT:XG:XC:XA": num
}

df = pd.DataFrame(data)

df.to_csv('C:/Users/crazy/OneDrive/Desktop/22-mers_filtered_data.csv', index=False)


# Print the split with the highest A, T, G, C count
print(f"The split sequence with the highest count of A, T, G, C is: {max_seq}")
print(f"Total count of A, T, G, C in this split: {max_count}")


# Calculate total counts for A, T, G, C across all sequences
total_A, total_T, total_G, total_C = 0, 0, 0, 0
for s in sequences:
    total_A += s.lower().count("a")
    total_T += s.lower().count("t")
    total_G += s.lower().count("g")
    total_C += s.lower().count("c")

# Pie chart
labels = 'A', 'T', 'G', 'C'
sizes = [total_A, total_T, total_G, total_C]
colors = ['#ff9999','#66b3ff','#99ff99','#ffcc99']

plt.figure(figsize=(8, 8))
plt.pie(sizes, labels=labels, colors=colors, autopct='%1.1f%%', startangle=140)
plt.title('Distribution of A, T, G, C across all sequences')
plt.axis('equal')  
plt.show()

# Bar graph
fig, ax = plt.subplots(figsize=(8, 6))
ax.bar(labels, sizes, color=colors)
ax.set_title('Count of A, T, G, C across all sequences')
ax.set_ylabel('Count')
ax.set_xlabel('Nucleotide Base')
plt.show()



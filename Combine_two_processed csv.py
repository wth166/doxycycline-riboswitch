import csv
from collections import defaultdict

def combine_files(file_path1, file_path2):
    combined_data = defaultdict(float)

    # Read data from the first file
    with open(file_path1, 'r') as file:
        reader = csv.reader(file)
        next(reader)  # Skip header
        for row in reader:
            sequence = row[0]
            count = float(row[1])
            combined_data[sequence] += count

    # Read data from the second file and combine with the first file
    with open(file_path2, 'r') as file:
        reader = csv.reader(file)
        next(reader)  # Skip header
        for row in reader:
            sequence = row[0]
            count = float(row[1])
            combined_data[sequence] += count

    return combined_data

def write_combined_data_to_csv(combined_data, output_file):
    with open(output_file, 'w', newline='') as outfile:
        writer = csv.writer(outfile)
        writer.writerow(["Sequence", "Combined Count"])
        for sequence, count in combined_data.items():
            writer.writerow([sequence, count])

    print(f"Combined data saved to '{output_file}'.")

def main():
    input_file1 = "results_1.csv"
    input_file2 = "results_2.csv"
    output_file = "results_12.csv"

    combined_data = combine_files(input_file1, input_file2)
    write_combined_data_to_csv(combined_data, output_file)

if __name__ == "__main__":
    main()

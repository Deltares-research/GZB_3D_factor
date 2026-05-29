def parse_pipe_active_blocks(filename):
    results = []

    with open(filename, 'r') as file:
        lines = file.readlines()

    i = 0
    head_step = 0
    while i < len(lines):
        line = lines[i].strip()

        # Detect start of a PIPE_ACTIVE block
        if line.startswith('Result "PIPE_ACTIVE"'):
            # Extract XXXX value
            
            match = re.search(r'Result "PIPE_ACTIVE" "Kratos" ([\d\.]+)', line)
            if match:
                xxxx_value = float(match.group(1))
            else:
                i += 1
                continue

            # Skip to "Values"
            while i < len(lines) and not lines[i].strip().startswith("Values"):
                i += 1
            i += 1  # Move past "Values"

            ones = 0
            zeros = 0

            # Read values until "End Values"
            while i < len(lines) and not lines[i].strip().startswith("End Values"):
                values_line = lines[i].strip()
                
                # Extract all integers from the line
                if len(values_line)>1:
                    numbers = re.findall(r'\d+', values_line)
                    for num in numbers:
                        if num == '1':
                            ones += 1
                        elif num == '0':
                            zeros += 1
                i += 1
            if zeros < 100:
                head_step +=1
                results.append({
                    'step': head_step,
                    'H': xxxx_value,
                    'Lp': ones,
                    'Ltot': zeros+ones
                })

        i += 1

    return results

if __name__=="__main__":
    import re
    import os
    cwd = os.getcwd()
    output_file = 'Results.txt'
    # Example usage
    with open(output_file, 'w') as f:
        f.write(f"STEP; HEAD; NOPEN; NTOTAL \n")
        for folder in os.listdir("./primary_erosion"):
            
            if folder.startswith("KSP"):
                print(folder)
                #try:
                for file in os.listdir(os.path.join("primary_erosion",folder)):
                    if file.endswith(".post.res"):
                        f.write(f"{folder}")
                        file_path = os.path.join("primary_erosion",rf'{folder}\{file}')  # Replace with your actual file path
                        pipe_data = parse_pipe_active_blocks(file_path)
                        
                        for entry in pipe_data:
                            print(f"step: {entry['step']}, Head: {entry['H']}, Pipe: {entry['Lp']}, Length: {entry['Ltot']}")
                            f.write(f"{entry['step']}; {entry['H']}; {entry['Lp']};{entry['Ltot']}\n")
                #except:
                 #   pass
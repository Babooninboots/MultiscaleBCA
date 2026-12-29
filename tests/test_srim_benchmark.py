import os
import subprocess
import re
import numpy as np

def run_srim_and_get_results():
    srim_dir = 'SRIM'
    os.chdir(srim_dir)
    
    # Ensure TRIMAUTO is 1
    with open('TRIMAUTO', 'w') as f:
        f.write('1\n')
        
    print('Running TRIM.exe in batch mode...')
    subprocess.run(['TRIM.exe'], check=True)
    
    # Parse RANGE_3D.txt
    print('Parsing RANGE_3D.txt...')
    ranges = []
    with open('SRIM Outputs/RANGE_3D.txt', 'r', encoding='latin1') as f:
        lines = f.readlines()
        start = False
        for line in lines:
            if 'DEPTH' in line and 'Y' in line and 'Z' in line:
                start = True
                continue
            if start:
                parts = line.strip().split()
                if len(parts) >= 1:
                    try:
                        x = float(parts[0]) # Depth in Angstroms
                        # Sometimes TRIM outputs stars or something
                        ranges.append(x)
                    except:
                        pass
    
    if not ranges:
        print("No ranges parsed. Make sure output is requested.")
        return 0, 0
        
    ranges = np.array(ranges)
    mean_rp = np.mean(ranges)
    std_rp = np.std(ranges)
    
    print(f'SRIM Mean Rp: {mean_rp:.2f} A')
    print(f'SRIM dRp: {std_rp:.2f} A')
    
    # Move back
    os.chdir('..')
    return mean_rp, std_rp

if __name__ == '__main__':
    run_srim_and_get_results()

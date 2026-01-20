import os
import yaml

# Load config
with open('config.yaml', 'r') as f:
    config = yaml.safe_load(f)

fastq_dir = config['fastq_dir']

# Write TSV
with open('samples.tsv', 'w') as f:
    f.write('sample\tcondition\n')
    seen_samples = set()
    
    for file in sorted(os.listdir(fastq_dir)):
        if file.endswith('.fastq.gz'):
            # Remove .fastq.gz and _1/_2 suffix
            sample_name = file.replace('.fastq.gz', '').rsplit('_', 1)[0]
            
            # Skip if already written (avoids duplicates for paired reads)
            if sample_name in seen_samples:
                continue
            seen_samples.add(sample_name)
            
            # Extract condition (everything before _Rep)
            condition = sample_name.split('_Rep')[0]
            f.write(f'{sample_name}\t{condition}\n')

print("✓ Created sample.tsv")


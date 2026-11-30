import argparse
import glob
import os
from typing import Set


def get_model_ids(models_dir: str) -> Set[str]:
	model_paths = glob.glob(os.path.join(models_dir, '*.mat'))
	return {os.path.splitext(os.path.basename(path))[0] for path in model_paths}


def get_sample_ids(samples_dir: str) -> Set[str]:
	sample_pattern = os.path.join(samples_dir, 'cff_corrected_*_samples.csv')
	prefix = 'cff_corrected_'
	suffix = '_samples.csv'
	sample_ids = set()

	for path in glob.glob(sample_pattern):
		filename = os.path.basename(path)
		if filename.startswith(prefix) and filename.endswith(suffix):
			sample_ids.add(filename[len(prefix):-len(suffix)])

	return sample_ids


def main() -> None:
	parser = argparse.ArgumentParser(
		description='Find subjects with model files but no cff_corrected sample CSV.'
	)
	parser.add_argument('--models_dir', required=True, help='Directory containing subject .mat model files')
	parser.add_argument('--samples_dir', required=True, help='Directory containing cff_corrected sample files')
	parser.add_argument('--out_txt', required=True, help='Output text file for subject IDs missing sample files')
	args = parser.parse_args()

	model_ids = get_model_ids(args.models_dir)
	sample_ids = get_sample_ids(args.samples_dir)
	missing_ids = sorted(model_ids - sample_ids)

	parent_dir = os.path.dirname(args.out_txt)
	if parent_dir:
		os.makedirs(parent_dir, exist_ok=True)

	with open(args.out_txt, 'w') as handle:
		for subject_id in missing_ids:
			handle.write(f'{subject_id}\n')

	print(f'Model IDs found: {len(model_ids)}')
	print(f'Sample IDs found: {len(sample_ids)}')
	print(f'Model IDs missing sample file: {len(missing_ids)}')
	print(f'Missing ID list saved to: {args.out_txt}')

	if missing_ids:
		print('\nFirst 20 missing IDs:')
		for subject_id in missing_ids[:20]:
			print(subject_id)


if __name__ == '__main__':
	main()

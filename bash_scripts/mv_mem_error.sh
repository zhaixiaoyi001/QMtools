#!/bin/bash

mkdir -p mem_err

for file in *.log; do
	if tail -n 1 "$file" | grep -qE "PrsmSu:  requested number of processors reduced to|vectors produced by pass"; then
		mv -- "$file" mem_err/ && echo "Moved: $file"
		base_name="${file%.log}"
		chk_file="${base_name}.chk"
		gjf_file="${base_name}.gjf"

		if [ -f "$chk_file" ]; then
			mv -- "$chk_file" mem_err/ && echo "Moved: $chk_file"
		else
			echo "chk file not found: $chk_file"
		fi

		echo "Removing for gjf file: $gjf_file"

		if [ -f "$gjf_file" ]; then
			rm -rf "$gjf_file"
		else
			echo "gjf file not found: $gjf_file"
		fi
	fi
done

echo "Operation completed"

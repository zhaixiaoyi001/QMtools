#!/bin/bash

mkdir -p finish

for file in *.log; do
	if tail -n 1 "$file" | grep -q "Normal t"; then
		echo "Processing file: $file"
		mv -- "$file" finish/ && echo "Moved: $file"
		base_name="${file%.log}"
		chk_file="${base_name}.chk"
		chk_file_ropt="${base_name%-ropt}.chk"
		chk_file_ropt2="${base_name%-ropt-2}.chk"
		gjf_file="${base_name}.gjf"

		echo "Looking for CHK file: $chk_file"

		if [ -f "$chk_file" ]; then
			mv -- "$chk_file" finish/ && echo "Moved: $chk_file"
		else
			echo "chk file not found: $chk_file"
		fi

		echo "Looking for ropt CHK file: $chk_file_ropt"

                if [ -f "$chk_file_ropt" ]; then
                        mv -- "$chk_file_ropt" finish/ && echo "Moved: $chk_file_ropt"
                else
                        echo "chk file not found: $chk_file_ropt"
                fi

		echo "Looking for ropt-2 CHK file: $chk_file_ropt2"

                if [ -f "$chk_file_ropt2" ]; then
                        mv -- "$chk_file_ropt2" finish/ && echo "Moved: $chk_file_ropt2"
                else
                        echo "chk file not found: $chk_file_ropt2"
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

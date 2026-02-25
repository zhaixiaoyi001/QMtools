#!/bin/bash
grep "B3LYP/6-31G*" -l * | grep '\.gjf$' | xargs sed -i "s/B3LYP\/6-31G\*/wB97XD\/def2TZVP scrf=(solvent=DiPhenylEther)/g"
for file in *.gjf; do
    if [ -f "$file" ]; then
	if ! grep -q "^%nproc=48$" "$file" || ! grep -q "^%mem=192GB$" "$file"; then
        	sed -i '2i\%nproc=48' "$file"
        	sed -i '3i\%mem=192GB' "$file"
	fi
    fi
done

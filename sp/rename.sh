#!/bin/bash
shopt -s nullglob

files=(bathy*.txt)
for ((idx = ${#files[@]} - 1; idx >= 0; idx--)); do
	i="${files[idx]}"
	numStr="${i//[^0-9]/}"
	# Leave names such as bathy_init.txt unchanged. An empty digit string
	# would otherwise be treated as index 0 and overwrite bathy0000.txt.
	if [[ -z "$numStr" ]]; then
		continue
	fi
	num=$((10#${numStr} * 2))
	new=$(printf "bathy%04d.txt" "${num}")
	# Index 0 doubles to itself; mv would fail with "same file".
	if [[ "$i" == "$new" ]]; then
		continue
	fi
	echo "Renaming ${i} to ${new}"
	mv -- "${i}" "${new}"
done

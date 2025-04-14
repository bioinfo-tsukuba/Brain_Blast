#!/bin/bash

echo "CPU Information:"
lscpu | grep -E '^Model name|^Socket|^Thread|^CPU\(s\)'

echo "Memory Information:"
free -h | grep Mem

echo "Disk Information:"
df -h | grep -E '^/dev/sd'

echo "Operating System:"
uname -a

echo "Graphics Card Information:"
lspci | grep VGA

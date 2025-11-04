# Script to subit water structure analysis code locally
for i in $(seq 1 144);
do
    python 3body_residues.py $i &
done
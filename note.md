REPL (interactive):
biotoolkit
Inside it, type things like:
help                        # list all commands
gc_content("ATGC")          # -> 0.5
reverse_complement("ATGC")
set x = complement("ATG")   # store a variable
ls                          # show variables
pipeline --fasta data/example.fasta --enzyme GAATTC --motif-len 4 --window 20
quit                        # exit

CLI (one-shot commands):
toolkit fasta data/example.fasta
toolkit translate ATGGCTTGGGGTTAA
toolkit mutate ATGGCA ATGCAT
toolkit digest ATGCGATCG GAATTC
toolkit pdp-brute "2 2 3 3 4 5 6 7 8 10"
toolkit pdp-bb "2 2 3 3 4 5 6 7 8 10"
toolkit motif-score data/motif_example.txt --motif-len 4
toolkit motif-search data/motif_example.txt --motif-len 4
toolkit reversals "6 1 2 3 4 5"
toolkit pancake "3 1 4 2"
toolkit pipeline --fasta data/example.fasta --enzyme GAATTC --motif-len 4 --window 20

Other:
python3 -m biotoolkit                          # REPL via module (also works)
python3 biotoolkit_gui.py                      # Bonus B — GUI (use the 3.9 venv for this: .venv/bin/python biotoolkit_gui.py)
python3 benchmark_bonus_a.py                   # Bonus A — parallel benchmark
python3 -m unittest discover -s tests -v      # run the test suite
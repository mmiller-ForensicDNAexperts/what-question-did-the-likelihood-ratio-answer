Frequency inputs. Table S1 is the authoritative calculation input. Locus 1 was chosen manually. The frequencies at loci 2–21 are reproduced using Python’s random.Random(20261102), drawing four integers per locus with randint(30, 220), in locus order, and dividing each integer by 1,000. This rule reproduces all twenty rows exactly.

Requirements: numpy==2.4.6
matplotlib==3.11.1

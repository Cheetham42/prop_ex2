# Progop_ex2

ex2 is a python program that takes a directory with energy files from the command lies and calculates the geometry at the lowest energy position, the stretching and bending frequencies and displays a 3d view of the PES.

## Installation

required packages:
os, numpy, scipy, matplotlib, argparse

## Usage

assumming the program is in the same directory as:

part2programming/Ex2/H2Ooutfiles/ 

and

part2programming/Ex2/H2Soutfiles/

```zsh
python3 ex2.py part2programming/Ex2/H2Ooutfiles/
```

This is the default output for the program, the size used is 0.3, only the inputted energies have been plotted

```zsh
python3 ex2.py part2programming/Ex2/H2Ooutfiles/ --size 0.7 
```
The size of the domain of the fit can be chosen as a fraction of each of the coordinates

```zsh
python3 ex2.py part2programming/Ex2/H2Soutfiles/ -fv 1
```

The fitted energy landscape can be plotted within the size.

```zsh
python3 ex2.py part2programming/Ex2/H2Soutfiles/ -fv 2
```

Or outside of the fitted size, showing how the fit works near the minimum, but for the harmonic potential being fitted, breaks down at larger distances.

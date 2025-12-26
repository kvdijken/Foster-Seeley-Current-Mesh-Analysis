
# Current Mesh analysis of Foster-Seeley detector

In this notebook you will find a current mesh analysis of the Foster-Seeley FM detector. Searching for mathematical descriptions online you will only find approximations. In this notebook no approximations have been done. It allows for

- coupling coefficients which are too large for the detector to work
- serial resistance in the inductors

Besides this it also allows for experimenting with component values to get a sense for what their effect on the circuit is. Changing the values updates the chart at once. It also allows you to get an estimate for component values before actually trying to build a circuit.

For easier implementation, in the analysis the peak detectors have been replaced  by simple high impedance loads and an arithmetic expression  that calculates the magnitude of the signal instead of implementing the diodes in the analysis. That does not affect the results however.

A goal of this notebook was to get a fairly simple, closed form expression for the output voltage over a frequency range. It is possible to get a closed form expression for the output voltage out of this notebook. It is not a simple expression however, it spans many lines. As such it does not provide any insight. Sympy is not able to simplify the expression, neither am I.

## Requirements

Python 3.11.5

marimo                        0.18.4
matplotlib                    3.8.0
matplotlib-inline             0.1.6
numpy                         1.26.3
pysmithchart                  0.4.1
scipy                         1.11.4
sympy                         1.12

Note that later versions of sympy (tested on 1.14) seem to be incapable to solve the matrix equation. I did not get deeper into this.

## Tested on:

Linux fedora 6.17.12-300.fc43.x86_64 #1 SMP PREEMPT_DYNAMIC Sat Dec 13 05:06:24 UTC 2025 x86_64 GNU/Linux



![[attachments/Pasted image 20251226115628.png]]
![[attachments/Pasted image 20251226115658.png]]
![[attachments/Pasted image 20251226115721.png]]
![[attachments/Pasted image 20251226115739.png]]
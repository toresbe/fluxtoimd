#!/usr/bin/env python3
# Peak shift compensation for flux transition intervals

#    This program is free software: you can redistribute it and/or
#    modify it under the terms of version 3 of the GNU General Public
#    License as published by the Free Software Foundation.

#    This program is distributed in the hope that it will be useful,
#    but WITHOUT ANY WARRANTY; without even the implied warranty of
#    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
#    General Public License for more details.

#    You should have received a copy of the GNU General Public License
#    along with this program.  If not, see
#    <http://www.gnu.org/licenses/>.


# Flux transitions close to each other read back further apart than they
# were written, at the expense of the longer intervals next to them. This
# moves each transition back toward its nearest neighbor, by a fraction of
# the difference between the intervals on either side of it.
def compensate(deltas, fraction):
    d = list(deltas)
    for i in range(len(d)):
        if 0 < i < len(d) - 1:
            yield d[i] + fraction * (2 * d[i] - d[i-1] - d[i+1])
        else:
            yield d[i]


# Find the fraction to give compensate() for a track: the one that leaves
# the intervals closest to whole numbers of half-bit cells, which is what
# they should be whatever the modulation.
#
# With each interval rounded to its number of cells, the sum of squares of
# what is left over after compensation is a quadratic in the fraction, so
# its minimum is found directly. The rounding goes wrong for some intervals
# when the shift is large, so this is repeated on the intervals as
# compensated so far, until the fraction no longer changes.
#
# cell is the nominal length of a half-bit cell, in the unit of the deltas.
# The actual length is measured for each window of intervals, to follow
# the speed of the drive.
def estimate(deltas, cell, rounds = 8, window = 256, max_cells = 8, max_fraction = 0.4):
    d = list(deltas)
    fraction = 0.0
    for r in range(rounds):
        if fraction != 0.0:
            c = list(compensate(d, fraction))
        else:
            c = d
        num = 0.0
        den = 0.0
        for start in range(0, len(d), window):
            w = c[start:start + window]
            t = cell
            for i in range(2):
                n = sum([round(x / t) for x in w])
                if n > 0:
                    t = sum(w) / n
            ideal = [round(x / t) for x in w]
            for i in range(1, len(w) - 1):
                if not (1 <= ideal[i-1] <= max_cells and 1 <= ideal[i] <= max_cells and 1 <= ideal[i+1] <= max_cells):
                    continue  # write splice, unformatted area or dropout
                j = start + i
                shape = (2 * d[j] - d[j-1] - d[j+1]) / t
                num += (d[j] / t - ideal[i]) * shape
                den += shape * shape
        if den <= 0.0:
            return 0.0
        last = fraction
        fraction = min(max(-num / den, 0.0), max_fraction)
        if abs(fraction - last) < 0.001:
            break
    return fraction

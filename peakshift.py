#!/usr/bin/env python3
# Peak shift compensation of flux transition intervals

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


# The length of a half-bit cell over some intervals, given its nominal
# length. The intervals add up to the same time with or without peak shift,
# so this follows the speed of the drive and nothing else.
def cell_length(intervals, cell):
    for i in range(2):
        cells = sum([round(x / cell) for x in intervals])
        if cells > 0:
            cell = sum(intervals) / cells
    return cell


# Find the fraction for compensate() that suits a track best.
#
# Every interval should be a whole number of half-bit cells, whatever the
# modulation, so a histogram of the intervals has a peak at each of those.
# The best fraction is the one that leaves the peaks narrowest, that is,
# with the least mean square distance from the intervals to their peaks.
#
# For as long as each interval stays with the same peak, that distance is a
# quadratic in the fraction, and its minimum is found directly. A different
# fraction moves some intervals over to another peak, so this is repeated
# from the new fraction until it no longer changes.
#
# cell is the nominal length of a half-bit cell, in the unit of the deltas.
# Intervals of more than max_cells are write splices, unformatted areas or
# dropouts, and are left out along with their neighbors.
def estimate(deltas, cell, window = 256, max_cells = 8, max_fraction = 0.4):
    d = list(deltas)
    fraction = 0.0
    for r in range(10):
        if fraction != 0.0:
            compensated = list(compensate(d, fraction))
        else:
            compensated = d
        num = 0.0
        den = 0.0
        for start in range(0, len(d), window):
            w = compensated[start:start + window]
            t = cell_length(w, cell)
            peak = [round(x / t) for x in w]
            for i in range(1, len(w) - 1):
                if not (1 <= peak[i-1] <= max_cells and 1 <= peak[i] <= max_cells and 1 <= peak[i+1] <= max_cells):
                    continue
                j = start + i
                # distance to the peak is error + fraction * slope
                error = d[j] / t - peak[i]
                slope = (2 * d[j] - d[j-1] - d[j+1]) / t
                num += error * slope
                den += slope * slope
        if den == 0.0:
            return 0.0
        last = fraction
        fraction = min(max(-num / den, 0.0), max_fraction)
        if abs(fraction - last) < 0.001:
            break
    return fraction

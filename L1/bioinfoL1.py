# -*- coding: utf-8 -*-
"""
Created on Fri Oct  2 14:52:37 2026

@author: Cozon
"""
import matplotlib.pyplot as plt

s = "ATCGACGTACTCGATT"
freq = {}

for c in s:
    if c in freq:
        freq[c] += 1
    else:
        freq[c] = 1

print(freq)

plt.figure()
plt.bar(range(len(freq)), list(freq.values()), align='center')
plt.xticks(range(len(freq)), list(freq.keys()))

plt.show()

freq2 = {}

for i in range(len(s) - 1):
  c = s[i : i + 2]
  if c in freq2:
    freq2[c] += 1
  else:
    freq2[c] = 1

print(freq2)

plt.figure()
plt.bar(range(len(freq2)), list(freq2.values()), align="center")
plt.xticks(range(len(freq2)), list(freq2.keys()), rotation=45)

plt.show()

freq3 = {}

for i in range(len(s) - 4):
  c = s[i : i + 3]
  if c in freq3:
    freq3[c] += 1
  else:
    freq3[c] = 1

print(freq3)

plt.figure()
plt.bar(range(len(freq3)), list(freq3.values()), align="center")
plt.xticks(range(len(freq3)), list(freq3.keys()), rotation=45)

plt.show()
          
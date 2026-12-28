"""Syndrome -> error pattern (up to 3 substitutions), computed from the matrix H.

Replaces the external syndromes_dict_identity.pkl file: it supports the same
`syndrome in table` and `table.get(syndrome)` calls that decoder.py makes.
"""
import numpy as np

GF4_MUL = [[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]]


class SyndromeTable:
    def __init__(self, matrix_file="H_matrix_identity.npy"):
        H = np.array(np.load(matrix_file)).astype(int)
        self.length = H.shape[1]
        self.single = {}
        for col in range(self.length):
            for value in (1, 2, 3):
                syndrome = 0
                for row in range(H.shape[0]):
                    syndrome = syndrome << 2 | GF4_MUL[value][H[row, col]]
                self.single[syndrome] = ((col, value),)
        items = list(self.single.items())
        self.double = {}
        for i, (s1, e1) in enumerate(items):
            for s2, e2 in items[i + 1:]:
                if e1[0][0] != e2[0][0]:
                    self.double.setdefault(s1 ^ s2, e1 + e2)
        self.cache = {}

    def _find(self, key):
        errors = self.single.get(key) or self.double.get(key)
        if errors:
            return errors
        for s1, e1 in self.single.items():
            pair = self.double.get(key ^ s1)
            if pair and e1[0][0] not in (pair[0][0], pair[1][0]):
                return e1 + pair
        return None

    def get(self, syndrome):
        if syndrome not in self.cache:
            errors = self._find(int(syndrome, 4))
            vector = None
            if errors:
                vector = np.zeros(self.length, int)
                for col, value in errors:
                    vector[col] = value
            self.cache[syndrome] = vector
        return self.cache[syndrome]

    def __contains__(self, syndrome):
        return self.get(syndrome) is not None

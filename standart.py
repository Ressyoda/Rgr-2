import copy
import itertools
EPS = 1e-9
def zeros(n, m):
    return [[0.0]*m for _ in range(n)]

def identity(n):
    I = zeros(n, n)
    for i in range(n):
        I[i][i] = 1.0
    return I

def mat_copy(A):
    return [row[:] for row in A]

def mat_sub(A, B):
    n, m = len(A), len(A[0])
    return [[A[i][j] - B[i][j] for j in range(m)] for i in range(n)]

def mat_mul(A, B):
    n, m, k = len(A), len(B), len(B[0])
    C = zeros(n, k)
    for i in range(n):
        for j in range(k):
            for t in range(m):
                C[i][j] += A[i][t]*B[t][j]
    return C
def mat_pow(A, k):
    n = len(A)
    R = identity(n)
    for _ in range(k):
        R = mat_mul(R, A)
    return R
def gauss(A):
    A = mat_copy(A)
    n, m = len(A), len(A[0])
    row = 0
    pivots = []

    for col in range(m):
        pivot = None
        for i in range(row, n):
            if abs(A[i][col]) > EPS:
                pivot = i
                break
        if pivot is None:
            continue

        A[row], A[pivot] = A[pivot], A[row]

        div = A[row][col]
        for j in range(col, m):
            A[row][j] /= div

        for i in range(n):
            if i != row:
                factor = A[i][col]
                for j in range(col, m):
                    A[i][j] -= factor * A[row][j]

        pivots.append(col)
        row += 1
        if row == n:
            break

    return A, pivots
def rank(A):
    R, _ = gauss(A)
    r = 0
    for row in R:
        if any(abs(x) > EPS for x in row):
            r += 1
    return r
def null_space(A):
    R, pivots = gauss(A)
    n, m = len(A), len(A[0])

    free_vars = [j for j in range(m) if j not in pivots]
    basis = []

    for free in free_vars:
        vec = [0]*m
        vec[free] = 1

        for i, p in enumerate(pivots):
            vec[p] = -R[i][free]

        basis.append(vec)
    return basis
def det(A):
    A = mat_copy(A)
    n = len(A)
    sign = 1

    for i in range(n):
        pivot = i
        while pivot < n and abs(A[pivot][i]) < EPS:
            pivot += 1
        if pivot == n:
            return 0

        if pivot != i:
            A[i], A[pivot] = A[pivot], A[i]
            sign *= -1

        for j in range(i+1, n):
            factor = A[j][i] / A[i][i]
            for k in range(i, n):
                A[j][k] -= factor * A[i][k]

    res = sign
    for i in range(n):
        res *= A[i][i]
    return res
def char_poly_eval(A, lam):
    n = len(A)
    I = identity(n)
    M = mat_sub(A, [[lam*I[i][j] for j in range(n)] for i in range(n)])
    return det(M)

def integer_roots(A, bound=20):
    roots = []
    for lam in range(-bound, bound+1):
        if abs(char_poly_eval(A, lam)) < EPS:
            roots.append(lam)
    return roots
def jordan_structure(A, lam):
    n = len(A)
    B = mat_sub(A, [[lam if i==j else 0 for j in range(n)] for i in range(n)])

    ranks = []
    null_dims = []

    k = 1
    while True:
        Bk = mat_pow(B, k)
        r = rank(Bk)
        ranks.append(r)
        null_dims.append(n - r)

        if k > 1 and null_dims[-1] == null_dims[-2]:
            break
        k += 1

    return ranks, null_dims
def print_result(A):
    print("\nМатрица A:")
    for row in A:
        print(row)

    roots = integer_roots(A)
    print("\nСобственные значения:", roots)

    for lam in roots:
        ranks, nulls = jordan_structure(A, lam)

        print(f"\nλ = {lam}")
        print("+---+-------------+---------------+")
        print("| k | rank(B^k)   | dim ker(B^k)  |")
        print("+---+-------------+---------------+")

        for i in range(len(ranks)):
            print(f"| {i+1} | {ranks[i]:11} | {nulls[i]:13} |")

        print("+---+-------------+---------------+")

        for i in range(1, len(nulls)):
            if nulls[i] == nulls[i-1]:
                print("q =", i+1)
                break


def run_tests():

    print("1:")
    A = [
    [2,1,0,0],
    [0,2,1,0],
    [0,0,2,1],
    [0,0,0,2]
    ]
    print_result(A)

    print("\n2:")
    A2 = [
        [1,0,0],
        [0,2,0],
        [0,0,3]
    ]
    print_result(A2)

    print("\n3:")
    A3 = [
        [2,1,0],
        [0,2,0],
        [0,0,2]
    ]
    print_result(A3)

    print("\n4:")
    A4 = [
        [0,1,0],
        [0,0,1],
        [0,0,0]
    ]
    print_result(A4)

if __name__ == "__main__":
    run_tests()


# A5 = jordan_block(16, 3)
# print_result(A5)
# def jordan_block(n, lam):
#     A = [[0]*n for _ in range(n)]
#     for i in range(n):
#         A[i][i] = lam
#         if i < n-1:
#             A[i][i+1] = 1
#     return A
# print("\n5: 16x16 ")
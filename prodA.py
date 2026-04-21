from sympy import Matrix, symbols, eye, pprint
import random

def jordan_block(lam, size):
    J = Matrix.zeros(size)
    for i in range(size):
        J[i, i] = lam
        if i < size - 1:
            J[i, i + 1] = 1
    return J


def block_diag(blocks):
    total_size = sum(b.shape[0] for b in blocks)
    J = Matrix.zeros(total_size)

    idx = 0
    for b in blocks:
        s = b.shape[0]
        for i in range(s):
            for j in range(s):
                J[idx + i, idx + j] = b[i, j]
        idx += s

    return J
def random_unimodular(n):
    M = Matrix.eye(n)

    for _ in range(n * 5):
        i, j = random.sample(range(n), 2)
        k = random.randint(-3, 3)
        if k != 0:
            M[i, :] = M[i, :] + k * M[j, :]

    return M

def generate_test(sizes, lam):
    blocks = [jordan_block(lam, s) for s in sizes]
    J = block_diag(blocks)

    n = J.shape[0]
    P = random_unimodular(n)

    A = P * J * P.inv()

    return A, J, P

def jordan_structure_sympy(A):
    A = Matrix(A)
    n = A.shape[0]

    lam = symbols('λ')

    print("\nХарактеристический многочлен:")
    pprint(A.charpoly(lam).as_expr().factor())

    eigenvals = A.eigenvals()

    print("\nСобственные значения:")
    for val, mult in eigenvals.items():
        print(f"{val} (кратность {mult})")

    result = {}

    for lam_val in eigenvals.keys():
        print(f"\n=== λ = {lam_val} ===")

        B = A - lam_val * eye(n)

        null_dims = []
        k = 1

        while True:
            Bk = B**k
            null_dim = n - Bk.rank()
            null_dims.append(null_dim)

            print(f"k={k}: dim ker={null_dim}")

            if null_dim == n:
                break

            if k > 1 and null_dims[-1] == null_dims[-2]:
                break

            k += 1

        result[lam_val] = null_dims

    return result
def extract_block_sizes(null_dims):
    a = null_dims
    b = [a[0]] + [a[i] - a[i - 1] for i in range(1, len(a))]
    b.append(0)

    sizes = []
    for k in range(len(a)):
        cnt = b[k] - b[k + 1]
        sizes += [k + 1] * cnt

    return sorted([x for x in sizes if x > 0], reverse=True)
def test_case(sizes, lam):
    print("\n" + "=" * 60)
    print(f"ТЕСТ: λ={lam}, блоки={sizes}")

    A, J_true, P = generate_test(sizes, lam)

    print("\nМатрица A:")
    pprint(A)

    print("\nОжидаемые блоки:", sizes)

    result = jordan_structure_sympy(A)

    for lam_val, nulls in result.items():
        calc_sizes = extract_block_sizes(nulls)

        print("\nВычисленные блоки:", calc_sizes)

        if sorted(calc_sizes, reverse=True) == sorted(sizes, reverse=True):
            print("все ок")
        else:
            print("ошибка")


def run_all_tests():
    print("Тесты")

    test_case([5], 2)
    test_case([3, 2, 1], 2)
    test_case([2, 2, 2], 3)
    test_case([1, 1, 1, 1], 4)
    test_case([4, 3, 2], 0)
    test_case([5, 4, 3, 2, 2], 1)

if __name__ == "__main__":
    run_all_tests()
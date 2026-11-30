"""Exact fourteen-point fourth-cube test. Coordinates are (x/2, (y+z√3)/2)."""
from itertools import combinations, permutations, product

DIRECTIONS = ((2, 0, 0), (-1, 0, 1), (-1, 0, -1), (0, 2, 0))


def image(word):
    return tuple(sum(direction[i] * bit for bit, direction in zip(word, DIRECTIONS))
                 for i in range(3))


def unit(p, q):
    x, y, z = [a - b for a, b in zip(p, q)]
    return y * z == 0 and x*x + y*y + 3*z*z == 4


def count_colorings(points, edges):
    assignment = []
    def extend():
        i = len(assignment)
        if i == len(points):
            return 1
        total = 0
        for c in range(3):
            if all(assignment[j] != c for j in range(i) if (j, i) in edges):
                assignment.append(c)
                total += extend()
                assignment.pop()
        return total
    return extend()


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def main():
    words = list(product(range(2), repeat=4))
    points = sorted(set(map(image, words)))
    require(len(points) == 14, "wrong number of points")
    require(len({(image(w), sum(w[:3]) % 2) for w in words}) == 16, "lost address")
    for a, b in combinations(words, 2):
        if sum(x != y for x, y in zip(a, b)) == 1:
            require(unit(image(a), image(b)), "wrong cube-edge length")
    contacts = {(i, j) for i, j in combinations(range(14), 2)
                if unit(points[i], points[j])}
    require(len(contacts) == 31, "two flower graphs and their matching")
    colors = count_colorings(points, contacts)
    require(colors == 12, "wrong extension count")
    require(sum(all(p[i] != i for i in range(3)) for p in permutations(range(3))) == 2,
            "wrong relative permutations")
    print("Q4, 14 distinct plane points, 31 unit contacts, 12 labelled 3-colorings.")


if __name__ == "__main__":
    main()

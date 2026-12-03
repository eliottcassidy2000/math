"""Compare the compiled tiled checker to an unrestricted bitset of three rows."""
from pathlib import Path
from subprocess import run
from sys import argv


def test(executable, shape, start, end, shifts, block):
    def value(i):
        if shape == 'octa':
            return (2*i**3+i)//3
        return i*(i+1)*(i+2)//6

    coins = []
    while value(len(coins)) <= end:
        coins.append(value(len(coins)))
    mask = (1 << (end+1))-1
    bits = 1
    for count in range(4):
        allowed = coins if count < 3 else coins[:shifts+1]
        new = 0
        for coin in allowed:
            new |= bits << coin
        bits = new & mask
    holes = end-start+1-(bits >> start).bit_count()
    result = run([str(executable), shape, str(start), str(end), str(shifts),
                  str(block), '2'], capture_output=True, text=True)
    assert result.returncode == bool(holes), (result, holes)
    assert int(result.stdout.split()[-1]) == holes, (result.stdout, holes)
    return holes


if __name__ == '__main__':
    binary = Path(argv[1]).resolve()
    for shape in ('octa', 'tetra'):
        results = [test(binary, shape, *window) for window in
                   [(64, 64, 3, 64), (0, 1149, 3, 128), (64, 25007, 4, 640),
                    (11008, 39787, 13, 1024), (224000, 499898, 24, 2048)]]
        print(shape, 'holes in five control windows', results)

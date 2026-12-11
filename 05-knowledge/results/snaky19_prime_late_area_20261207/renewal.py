"""Attainable joint group elements at exactly t units of literal inverse time."""
from forks import IDENTITY, TURN, compose


def layer_sizes(geometric):
    blocks = [None, TURN[1]]
    log_g = {pow(8,i,19): i for i in range(6)}
    log_a = {pow(2,i,19): i for i in range(18)}
    layers = [{IDENTITY}]
    counts = [1]
    for t in range(1, 151):
        while len(blocks) <= t:
            blocks.append(compose(blocks[-1], TURN[0]))
        result = set()
        for k in range(1, t if geometric else min(t,3)):
            result.update(compose(g, blocks[k]) for g in layers[t-k-1])
        assert all((-2*log_g[a]+3*log_a[b]-t)%6 == 0 for a,_,b,_ in result)
        layers.append(result)
        counts.append(len(result))
        if counts[-2:] == [6498,6498]:
            return counts
    raise AssertionError("No full phase before cutoff")


if __name__ == "__main__":
    for geometric in (False,True):
        values = layer_sizes(geometric)
        start = 1 + max(t for t,n in enumerate(values) if n<6498)
        print("all k" if geometric else "k=1,2", "persistent saturation", start,
              "preceding and first two full sizes", values[start-1:start+2])

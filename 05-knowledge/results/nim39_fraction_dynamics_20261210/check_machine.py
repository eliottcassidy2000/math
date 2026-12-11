"""Compile counter instructions to ordinary first-applicable FRACTRAN and replay."""
from collections import defaultdict
from itertools import count, product
from math import gcd, isqrt, prod


def primes():
    for n in count(2):
        if all(n % d for d in range(2, isqrt(n) + 1)):
            yield n


class Compiler:
    """Store wires by producers; a pending write is always an isolated low-priority relay."""

    def __init__(self, instructions, register_count):
        self.program = instructions
        self.fresh = primes()
        self.tick = next(self.fresh)
        self.registers = [next(self.fresh) for _ in range(register_count)]
        self.states = [next(self.fresh) for _ in instructions]
        self.accept = next(self.fresh)
        self.sources = self.registers + self.states
        self.clocks = {p: next(self.fresh) for p in self.sources}
        self.outputs = defaultdict(list)
        self.buffer = {}
        self.gates = []
        self.gate_ready = []
        for state, instruction in zip(self.states, instructions):
            op = instruction[0]
            if op in ("accept", "reject"):
                continue
            _, r, *targets = instruction
            if op == "inc":
                self.buffered_output(state, self.registers[r])
                branches = [(state, targets[0])]
            else:
                assert op == "dec"
                value = self.registers[r]
                branches = [(self.gate("and", state, value), targets[0]),
                            (self.gate("and", state, ("zero", value)), targets[1])]
            for flag, dest in branches:
                self.buffered_output(flag, self.states[dest])
                if instructions[dest][0] == "accept":
                    self.buffered_output(flag, self.accept)
                if instructions[dest][0] not in ("accept", "reject"):
                    self.buffered_output(flag, self.tick)
            for j, reg in enumerate(self.registers):
                if op == "dec" and j == r:
                    continue
                self.buffered_output(self.gate("and", state, reg), reg)
        self.rules = self.assemble()

    def buffered_output(self, source, target):
        if target not in self.buffer:
            self.buffer[target] = next(self.fresh)
        self.outputs[source].append(self.buffer[target])

    def gate(self, kind, *inputs):
        signal = next(self.fresh)
        ready, returned = next(self.fresh), next(self.fresh)
        self.gates.append((kind, signal, ready, returned))
        self.gate_ready.append(ready)
        for operand in inputs:
            self.outputs[operand].append(signal)
        return signal

    def assemble(self):
        rules = []
        for p in self.sources:
            clock = self.clocks[p]
            rules.extend([(prod(self.outputs[p]), p*clock),
                          (prod(self.outputs[("zero", p)]), clock)])
        for kind, g, ready, returned in self.gates:
            pulse = prod(self.outputs[g])
            if kind == "and":
                rules.extend([(returned, ready*g), (pulse, g)])
            else:
                assert kind == "or"
                rules.extend([(returned*pulse, ready*g), (1, g)])
        rules.extend((ready, returned) for _, _, ready, returned in self.gates)
        rules.extend((target, buffer) for target, buffer in self.buffer.items())
        rules.append((prod(self.clocks.values()), self.tick))
        return rules

    def encode(self, state, counters):
        result = prod(self.gate_ready) * self.states[state] * prod(p**c for p, c in zip(self.registers, counters))
        op = self.program[state][0]
        if op == "accept":
            return result * self.accept
        return result if op == "reject" else result*self.tick


def step(n, rules):
    for index, (a, b) in enumerate(rules):
        if n % b == 0:
            return index, n//b*a
    return None


def binary_fanout(compiler):
    """Each relay owns its denominator. Distinct leaves may emit the same prime."""
    relays = []

    def split(factors):
        token = next(compiler.fresh)
        if len(factors) == 1:
            relays.append((factors[0], token))
        else:
            mid = len(factors)//2
            left, right = split(factors[:mid]), split(factors[mid:])
            relays.append((left*right, token))
        return token

    guards = []
    for a, b in compiler.rules:
        rest = a
        factors = []
        for divisor in primes():
            if divisor*divisor > rest:
                break
            while rest % divisor == 0:
                rest //= divisor
                factors.append(divisor)
        if rest > 1:
            factors.append(rest)
        if len(factors) > 2 or (len(factors) == 2 and factors[0] == factors[1]):
            a = split(factors)
        guards.append((a, b))
    return relays + guards


def doubled(compiler, rules):
    intermediates = [next(compiler.fresh) for _ in rules]
    relays = [(a, p) for (a, _), p in zip(rules, intermediates)]
    guards = [(p, b) for (_, b), p in zip(rules, intermediates)]
    return relays + guards + [(1, compiler.accept)]


def check_graph(rules, both_sides=False):
    assert all(b > 1 and gcd(a, b) == 1 for a, b in rules)
    checked = [b for _, b in rules]
    if both_sides:
        checked.extend(a for a, _ in rules)
    for b in checked:
        p = next((d for d in range(2, isqrt(b) + 1) if b % d == 0), None)
        if p is not None:
            q = b // p
            assert q != p and all(q % d for d in range(2, isqrt(q) + 1))
    assert all(sum(gcd(b, d) > 1 for _, d in rules) <= 2 for _, b in rules)


def check_round(compiler, state, counters):
    n = compiler.encode(state, counters)
    op, register, *dest = compiler.program[state]
    if op == "inc":
        counters[register] += 1
        target = dest[0]
    elif counters[register] > 0:
        counters[register] -= 1
        target = dest[0]
    else:
        target = dest[1]
    expected = compiler.encode(target, counters)
    first = step(n, compiler.rules)
    assert first is not None and first[0] == len(compiler.rules)-1
    n = first[1]
    for _ in range(500):
        nxt = step(n, compiler.rules)
        if nxt is None or nxt[0] == len(compiler.rules)-1:
            assert n == expected
            return
        n = nxt[1]
    raise AssertionError("unfinished macrostep")


def main():
    # Includes increment self-loops, positive/zero branching, and two terminating outputs.
    instructions = [("inc", 0, 0), ("dec", 0, 2, 4), ("inc", 1, 3),
                    ("dec", 1, 5, 1), ("reject",), ("accept",)]
    compiler = Compiler(instructions, 2)
    check_graph(compiler.rules)
    binary = binary_fanout(compiler)
    check_graph(binary, both_sides=True)
    padded = doubled(compiler, binary)
    check_graph(padded, both_sides=True)
    for state, x, y in product(range(4), range(5), range(5)):
        check_round(compiler, state, [x, y])
    for x, y in product(range(5), repeat=2):
        n = compiler.encode(1, [x, y])
        base, padded_state = n, n
        direct = n
        while (old_direct := step(direct, compiler.rules)) is not None:
            direct = old_direct[1]
        steps = 0
        while (old := step(base, binary)) is not None:
            base = old[1]
            for _ in range(2):
                new = step(padded_state, padded)
                assert new is not None
                padded_state = new[1]
            assert padded_state == base
            steps += 1
            assert steps < 500
        assert base == direct
        final = step(padded_state, padded)
        assert (final is not None) == (x > 0)
        if final:
            assert final[0] == len(padded)-1 and step(final[1], padded) is None
    print(f"100 compiled round checks, 25 padded full runs, {len(compiler.rules)} raw, {len(binary)} binary, {len(padded)} padded fractions.")


if __name__ == "__main__":
    main()

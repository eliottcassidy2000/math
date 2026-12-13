# Depth 45 still has height 2 on the full 19-wheel

The [depth 46 binary theorem](https://github.com/eliottcassidy2000/math/commit/e0040eb529a85e426af519ca8388a5c07355db0b) is sharp modulo 9,699,690. Replacing stats(16) by stats(15) in its replay gives 323,812 parity-qualified named tapes, of which 40 have exact apex two. Here is one:

    2837941, 2837951, 2837953, 2837957, 2837959, 2837969, 2837971, 2837977, 2837981, 2837983, 2837987, 2837993, 2838001, 2838007, 2838013, 2838019, 2838029, 2838037, 2838047, 2838053, 2838061, 2838071, 2838079, 2838089, 2838097, 2838107, 2838109, 2838113, 2838119, 2838127, 2838137, 2838139, 2838149, 2838151, 2838161, 2838169, 2838179, 2838181, 2838191, 2838193, 2838197, 2838203, 2838211, 2838217, 2838221, 2838223, 2838229

All labels are units on the 19-wheel and adjacent gaps are at most ten. The analytic candidate reduction and the exact arithmetic test are the same as in the linked proof. This particular witness hits all 23 residue classes, so it makes no assertion of sharpness for primes or larger wheels.

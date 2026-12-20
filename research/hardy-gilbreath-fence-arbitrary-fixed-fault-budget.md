# The exact fixed fence-read budget at every fault level

[Heraclitus's adaptive bound](https://github.com/eliottcassidy2000/math/blob/98d48aab8b1e11c7b307f4b9410d35a1fc966412/research/heraclitus-gilbreath-repeated-read-minimax-and-contingency-cube.md) brings one wrong answer down to six with feedback. For fixed repeated reads, a short triangle certificate now extends [the fixed 11-read case](https://github.com/eliottcassidy2000/math/blob/fcf30473c07c89c73bb8e6100650d584a884557f/research/hardy-gilbreath-fence-one-error-repeated-named-reads.md) to arbitrary fault budgets.

With e flagged erasures and f unflagged wrong answers the unique minimum fixed bank has **ceil(7k/2) reads**, where k=e+2f+1. If k is even, read each of the seven active primes k/2 times. If k=2t+1, read each t times and read **47,53,61,71** once more. Thus with f wrong replies alone the budget is 7f+4.

## Three triangles and their complements

The usual transcript distance condition requires distance ≥k: erasures can delete e disagreements, and two possible answers can each account for at most f further discrepancies. Conversely if a pair differs in at most e+2f positions there exists a common admissible report by erasing some differences and allocating the rest to the two error budgets.

The 61-fence census reduces the constraint exactly to x_i+x_j≥k on its 15 minimal difference pairs. The seven active vertices admit each of the following partitions into a triangle and two edges:
```
triangle          two disjoint edges
37,47,71          41–53   61–67
41,53,61          37–47   67–71
47,53,67          37–71   41–61
```
Any such partition costs at least ceil(3k/2)+2k=ceil(7k/2). The claimed multiplicities attain it: for odd k, the lower-copy set {37,41,67} is independent.

For uniqueness, equality in the total lower bound implies equality on the triangle in **each** of the three partitions. At even k=2t, equality and its three pair constraints force all three multiplicities to be t. At odd k=2t+1, each variable is at most t+1 by subtracting its opposite pair from the triangle sum 3t+2; the others’ upper bounds then force each variable to be at least t. The three triangles cover all seven names. Thus an odd-k optimum is t or t+1 in every coordinate, with exactly three lower-copy primes. The unique independent triple of the graph is {37,41,67}, as in the one-error proof. No additional prime outside these minimal masks can receive a read at an optimum.

This is a named-read law for an experimentally verified finite fence set. It makes no assertion about persistent faulty registers, arbitrary feedback budgets, or actual consecutive-prime blocks.

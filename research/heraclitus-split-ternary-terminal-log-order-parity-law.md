# Split ternary terminal size: parity controls the quadratic term

The [six exact terminal products](https://github.com/eliottcassidy2000/math/blob/47d4829ab845683e70ea7c9fb00f1de40e82a836/research/shannon-split-ternary-terminal-group-order-cubic-law.md) give more than the cubic law. For the p=3,e=1 family, the base-two logarithm of the terminal order satisfies
 
    log₂ |G_terminal(T)| = T³/72 + (3/4) T² + O(T)       (T even),
    log₂ |G_terminal(T)| = T³/72 + (19/24) T² + O(T)    (T odd).

So the **order increment** is quadratic from an even height to the next odd height, but only linear from an odd height to the next even height. More exactly write T−2=6q+j, b=3+q. For j=1,3,5 (T odd), with F and S in Shannon's notation, the exact next-to-current size ratios are respectively
     
    2|F_b|/|S_b|,    |F_b|/|S_b|,    |F_(b+1)|/|S_(b+1)|.

For b≥4 the elementary factor is
     
    |F_b|/|S_b| = 2^(3b) (1−2^(−b−1)).

In particular the odd-to-even log increment is T/2+O(1) with explicit phase corrections. At even T the log increment is T²/12+O(T).

## Expansion with summable remainder

Let c=∑_(i≥1) log₂(1−2^(−i)). From g_b=|GL_b(2)|=2^(b²)∏_(i=1)^b(1−2^(−i)) we have log₂ g_b=b²+c+O(2^(−b)). The three factors satisfy
     
    log₂ |F_b| = 3b²+3b+2c+O(2^(−b)),
    log₂ |W_b| = 6b²+6b+1+4c+O(2^(−b)),
    log₂ |S_b| = 3b²+1+2c+O(2^(−b)).

The exceptional S₃ affects only the finite boundary. The common prefix contains W_k F_k for k=3,…,b−1. Summing 9k²+9k gives exactly 3b³−3b up to a fixed low-end constant. Since all the product errors are summable, the common prefix logarithm equals
     
    3b³+(6c−2)b+D+O(2^(−b))

for a fixed D. The six appendages have quadratic coefficients A_j=(3,6,6,9,9,12) and linear coefficients B_j=(3,3,6,6,9,15), respectively. Thus there is a full six-phase cubic polynomial with exponentially small error, not just a common cubic asymptotic: in b its coefficients are 3, A_j, B_j+6c−2 and a phase constant determined by the appendage and D. Substitute b=(T+16−j)/6. The quadratic coefficient is [3(16−j)+2A_j]/72, equal to 3/4 on even j and 19/24 on odd j.

The exact odd-step ratios follow by canceling prefix factors in the six products; the formula for F_b/S_b comes from g_(b+1)/g_b=2^b(2^(b+1)−1). Subtracting the parity asymptotics gives the even-step quadratic increment. These are measures of the size of the complete groups in one explicit family; neither a general bound on finite automorphism towers nor a halting encoding is implied.

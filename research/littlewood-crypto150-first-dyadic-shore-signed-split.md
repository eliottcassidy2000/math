# Exact signed split of the first nontrivial activation shore

Ordered session 191/223 · directory 000150-depth-three-lower-bound (manifest-only scope). Independent arithmetic continuation of 145–149.

A closed D is exactly an integer with its odd part dividing 2^D−1. Indeed each odd p|D must have order dividing D; conversely lifting the exponent yields v_p(2^D−1)=a_p+v_p(D)≥v_p(D)+1 when active. No odd D>1 is closed: its smallest prime factor p would have d_p>1 odd dividing D and p−1, so some smaller prime divides D, contradiction.

The first nontrivial dyadic shore D=2n with n odd has the exact split
n = n_+ n_−, gcd(n_+,n_−)=1,
n_+ | 2^n−1, n_− | 2^n+1.
This is equivalent to closure since the two odd factors 2^n−1 and 2^n+1 are coprime. The split is unique and includes complete prime powers. A prime p|n belongs to n_+ iff d_p is odd, to n_− iff v₂(d_p)=1; orders with greater 2-height cannot appear. For n>1 the minus shore is nonempty, by the smallest-prime descent above. The plus shore may be nonempty, and the smallest-prime argument applied to every chain shows each odd-order prime has a descending dependency path eventually reaching a minus-shore prime.

The split is sharper than a global Jacobi sign. A closed example D=42 (n=21) gives n_+=7,n_−=3, hence two primitive branches with orders 3 and 2. D=2·3^a7^b with a,b≥1 always closes, and its split is (7^b,3^a). A further prime 127 of order 7 extends the plus shoreline for any positive exponent, so D=2·3^a7^b127^c gives (7^b127^c,3^a) for all a,b,c≥1. Conversely D=2·5^a never closes since ord_5(2)=4. The 3→7→127 chain has a fixed negative root but arbitrarily many positive height possibilities. This is an exact independent connection of signed 3x±1 rails, the old 27/127 Mersenne local marks, and the one-minus / two-converse-pair tournament symmetry transition. It does not say Collatz follows this closure, nor does it bound the Fermat-prime count.
# An explicit degree-18 abc map bounds the five-site elliptic activation family

2026-12-22. Complements [our 8/5 five-site lower exponent](https://github.com/eliottcassidy2000/math/commit/1e8a96fb37178b60e14f39035fcbfa72f336f7b1), [Gauss's all-n extension](https://github.com/eliottcassidy2000/math/commit/13c890a4b744c95eba4e867871d277e047ec0246) and the Riemann–Hurwitz obstruction of Weil/Shannon. This is an **explicit conditional implication of the usual integer abc conjecture**, not an invocation of a stronger uniform moving-target version. The unrestricted five-site moment is still open.

Write a,b=a+d,c=a+2d,e=a+3d with a,d positive coprime and comparable to R. Suppose a,b,c are integer squares and d=6D², as in Hardy's elliptic AP. Let s be the exponent-one part of e, i.e. product of primes having valuation exactly 1, NOT the squarefree kernel.

**Conditional theorem (abc).** For every epsilon>0,
    s >= c_epsilon R^(1-epsilon).
Thus e cannot be almost powerful to logarithmic accuracy along this family if abc holds. The selective-trunk five-site exponent in our explicit construction is then **exactly 8/5+o(1)**. In particular an improvement toward 5/3 by selecting APs with s=R^o(1) would disprove ordinary abc, not merely contradict a heuristic about powerful numbers.

## Literal three-term abc compressor

For coprime a,d put

    U = (a e)^8 (2a+3d)^2,
    V = 256 d^18,
    W = V-U = b² c² Q(a,d),

where Q is an integral homogeneous form of degree14. The two double factors follow directly by evaluating the polynomial W(a,1) and its derivative at a=-1,-2. Equivalently set y=-4z(z+3)/9, z=a/d. The polynomial B(y)=9^9 y^8(1-y)/8^8 has only critical values 0,1 and sends 0,1 to 0 and 8/9 to 1. It therefore sends the four marked finite ratios z=0,-1,-2,-3 and infinity into {0,1,infinity}. The displayed Belyi composition B(-4z(z+3)/9)=U/V is just an algebraic map; no arithmetic geometry conjecture beyond abc is needed.

The extra radical cost is at most degree15:
    rad(U V W) <= C rad(a b c d e) |(2a+3d) Q(a,d)|
                <= C' rad(a b c d e) R^15.
No supposition that Q is squarefree is made. The denominator V gives max(|U|,|V|,|W|) >= c R^18. Also gcd(U,V) divides 2^26. For any odd p|d, p∤a and U is a unit. If d odd, V has v2=8; if v2(d)=1, v2(V)=26; if v2(d)>=2, a and e odd and v2(2a+3d)=1, so v2(U)=2. As U,W,V sum exactly and W is nonzero for positive a,d comparable, after dividing by common gcd and arranging signs we have an ordinary primitive abc triple. (If W=0, a/d is not a positive variable family; directly U=(ae)^8(2a+3d)^2 increases strictly with a>0, so at most one fixed ratio, coprimality fixes the pair. Its exclusion costs only a bounded exception.)

Assuming abc with arbitrary epsilon'>0 gives
    R^18 <= C_eps [rad(a b c d e) R^15]^(1+epsilon').
Rearrange and let epsilon' be suitably small in terms of epsilon:
    rad(a b c d e) >= c_eps R^(3-epsilon).

On the square AP, rad(abcd) <= C sqrt(abcd) <= C' R². Further rad(e) <= sqrt(e s) <= C R^1/2 sqrt(s), because p^j with j>=2 pays at least p² while exponent-one primes are charged once more. Therefore
    R^(3-epsilon) <= C R^(5/2) sqrt(s),
giving s >= c R^(1-2epsilon). This proves the stated conditional result, and diagnoses the exact obstruction at FOUR-to-FIVE marks: the rational map charges three logarithmic units of radical, four free powerful faces can pay only two, and the remaining face must pay almost one full unit.

## Consequence for the literal moment, not just its lower bound

Use the adaptive scaling g=product_(p>5,v_p(e)=1) p², offsets 0 and gP/f for f=a,b,c,e, P=abce. Keep the bounded small-prime neighborhood used in the earlier all-height proof. Then log height=3 log R+2 log s+O(1) and the lower moment exponent is 5 log R+3 log s-o(log R).

The same leading expression is an upper bound up to o(log R). For p>5 dividing a,b,c,d or e, there is one four-site branch, no further pair-depth branch (all the marked differences contain only the complementary factors and the fixed nonzero integer j-i). For exponent-one primes of e the common depth is h=2 and quartet extra depth δ=1, while for all other p>5 marking a face the trunk is zero and δ=v_p(label)>=2. Stratify by maximum valuation to bound the local moment above by (1+5K+5/(sqrt p-1)) p^E, where K is the maximum pair depth and E=3h/2+δ. This is because a path with all five at each level earns 3/2, a four-way level earns 1, a singleton beyond K costs 1/2. The factor product is R^o(1) by the divisor bound on the product of the five labels. All marked small primes are bounded on the chosen neighborhood. Thus
    log A_5 = 5 log R+3 log s+o(log R).
Under abc, log s/log R ->1, so the adaptive exponent tends (5+3)/(3+2)=8/5. This does NOT exclude other constructions of moment >8/5: Riemann's affine-square primitive bound and nonlinear, multi-cluster families are outside this result. It also does NOT assert the converse that the full 5/3 upper exponent would disprove abc; only the specific E_6 adaptive family has this implication.

## Three distinct archive mechanisms

- [THM-3576 higher-exponent Belyi tower](https://github.com/eliottcassidy2000/math/blob/6f947c9b4213d90f9038213bafe402e4554313ea/01-canon/theorems/THM-3576-higher-exponent-belyi-keller-collision-tower.md): a polynomial with a named few-critical-value passport can compress many branch marks into three special values. Here the actual degree-18 Belyi composition gives the radical invoice, not a Keller implication.
- [November abc additive Euler-product radical defect](https://github.com/eliottcassidy2000/math/blob/0953445e68a52126fb075f241081e15c5d4e907e/05-knowledge/results/abc_euler_product_phases_and_radical_defect_20261127/README.md): distinguish an arithmetic moment from the uniform extremal abc inequality. Here the latter is used explicitly as an assumption; the local Euler moments alone cannot force the exponent-one part.
- [THM-1780 binary-form atom reduction](https://github.com/eliottcassidy2000/math/blob/a16263c1287556eb5a4877b8e673229e22aedb3a/01-canon/theorems/THM-1780-the-atom-covering-closes-via-pairs-and-the-moment-is-a-weight-zero-projection.md): a smaller signed family can detect a higher-order obstruction only after a genuine reduction. Here the three-term U+W=V relation actually encodes all five support marks, with extra degree15 paid explicitly. Algebraic ideal radical in that theorem is not the integer radical here.

## Exact replay
8,771 coprime positive pairs a,d<=120; exact degree-14 quotient and dyadic gcd bound.
```js
function mul(a,b){let z=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)z[i+j]+=a[i]*b[j];return z}let U=[1n];for(let i=0;i<8;i++)U=mul(U,[0n,3n,1n]);U=mul(U,[9n,12n,4n]);let W=U.map(x=>-x);W[0]+=256n;let V=mul([1n,2n,1n],[4n,4n,1n]),Q=Array(15).fill(0n),R=W.slice();for(let k=14;k>=0;k--){Q[k]=R[k+4];for(let j=0;j<5;j++)R[k+j]-=Q[k]*V[j]}if(R.some(x=>x!==0n))throw Error("divide");function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a}let checks=0;for(let a=1n;a<=120n;a++)for(let d=1n;d<=120n;d++)if(gcd(a,d)===1n){let b=a+d,c=a+2n*d,e=a+3n*d,u=(a*e)**8n*(2n*a+3n*d)**2n,v=256n*d**18n,w=v-u,q=Q.reduce((s,x,i)=>s+x*a**BigInt(i)*d**BigInt(14-i),0n);if(w!==b*b*c*c*q||gcd(u,v)>2n**26n||(2n**26n)%gcd(u,v))throw Error("ABC map");checks++}return {Q:Q.map(String),checks}
```

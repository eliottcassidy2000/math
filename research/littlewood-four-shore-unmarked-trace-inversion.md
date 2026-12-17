# Four shores recover all companion traces without a marked shore

The [marked three-shore triangle](https://github.com/eliottcassidy2000/absolute-shtuka/blob/fca24e21ec97bbb567728d454e9cee0685d1b96c/sources/project11-trace-ideal-marked-three-sheet-tournament.md) gives the unmarked trace 3·tr(C^j) at length 3j. A fourth shore removes the lost mod-3 digit without adding a projection to the observer. This is a weighted tournament construction; unused edges have zero weights. It is not a construction of an unweighted tournament invariant or a terminal absolute-shtuka witness. It preserves both the [fixed-product scalar toll](https://github.com/eliottcassidy2000/absolute-shtuka/blob/88d99e6ad949f528147d9f6f12bb1a14e2e62bba/sources/project11-colliding-product-trace-ideal-exact-shift-toll.md) and the [paired directional Smith test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0d1b9c1e6c0ae4aa27f2b47a809fafc634a1314d/sources/project11-directional-shift-stabilizer-hankel-smith.md).

Take four shores of size D with nonzero transfer blocks
```
A -> B : C
B -> C_shore : I
C_shore -> A : I
C_shore -> E : I
E -> A : I
```
Complete every unused pair in either direction with weight zero. No pair is required in both directions, and even the diagonal of C lives on cross-shore edges. In the given integral frame, write T for the 4D×4D matrix and u_l=tr(T^l), m_j=tr(C^j). The symbol C_shore denotes the third shore, not the matrix.

Eliminating the three nonbase shores from I−zT by block triangular operations gives
```
det(I−zT)=det(I−(z³+z⁴)C).
```
In fact the eliminated block has determinant one, and the only first returns to A have lengths 3 and 4 and transfer C. Logarithmic differentiation can be written as -zF'/F over any commutative ring, without introducing logarithm denominators. By the formal matrix inverse, it follows that
```
Σ_(l≥1) u_l z^l
  = Σ_(j≥1) (3+4z)(1+z)^(j−1) m_j z^(3j).
```
Consequently u_(3j) is 3m_j plus earlier moments, and u_(3j+1) is (3j+1)m_j plus earlier moments. The combination
```
w_j = u_(3j+1) − j u_(3j)
```
is m_j plus an **integer** combination of m_1,…,m_(j−1). This is a unitriangular register. Given D and those 2D raw unmarked reads through length 3D+1, all first D companion moments are recovered at the **same modulus**, simultaneously for every modulus. The corresponding full-bank ideals and their truncated Smith/Hankel tests can be computed after this inverse. This does not assert that arbitrary sparse raw reads suffice. On the older hidden pair, m_2=u_7−2u_6=18 versus 0 modulo 27; no shore marking or extra mod-3 digit is needed.

More generally, two return lengths a,a+b with 0<b<a and the same transfer give leading coefficients a and aj+b at lengths aj and aj+b. Their gcd is gcd(a,b). If this gcd is one, an integer Bézout combination gives the same unitriangular recovery. If g>1, every coefficient of (a+(a+b)z^b)(1+z^b)^(j−1) is divisible by g. Thus all unmarked positive return traces vanish mod every prime dividing g, independently of C. The short triangle-only loss is therefore a return-length obstruction for that scaffold, not a universal feature of unmarked traces. Four shores are minimal for a uniform construction with each shore of size D on a loopless oriented support: at D=1 any orientation on at most three vertices has no cycles or just an oriented triangle, and all its positive traces vanish mod 3.

The earlier [one-backward-arc trace bank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/matrix-tournament/one-backward-arc-unimodular-trace-bank.md) gives a different useful comparison: independent primitive cycle lengths there yield a diagonal trace-price lattice across many literal boards. Here the overlapping first-return choices give consecutive pivot coefficients on **one** weighted board. Neither result says that unmarked traces capture labels or reconstruct C itself.

## Exact replay

```js
const zero=n=>Array.from({length:n},()=>Array(n).fill(0n));
const eye=n=>zero(n).map((r,i)=>(r[i]=1n,r));
const mul=(a,b)=>a.map(r=>b[0].map((_,j)=>r.reduce((z,x,k)=>z+x*b[k][j],0n)));
const tr=a=>a.reduce((z,r,i)=>z+r[i],0n);
function alltr(T,N){
 let p=eye(T.length),out=[BigInt(T.length)];
 for(let i=1;i<=N;i++){p=mul(p,T);out.push(tr(p));}
 return out;
}
function board(C){
 const D=C.length,T=zero(4*D),I=eye(D);
 for(const [a,b,M] of [[0,1,C],[1,2,I],[2,0,I],[2,3,I],[3,0,I]])
  for(let i=0;i<D;i++)for(let j=0;j<D;j++)T[a*D+i][b*D+j]=M[i][j];
 return T;
}
function choose(n,k){
 if(k<0||k>n)return 0n;
 let t=1n;for(let i=1;i<=k;i++)t=t*BigInt(n+1-i)/BigInt(i);
 return t;
}
const c=(i,l)=>3n*choose(i,l-3*i)+choose(i-1,l-3*i-1);
for(let seed=0;seed<12;seed++){
 const D=2+seed%4;
 const C=zero(D).map((r,i)=>r.map((_,j)=>BigInt(((i*19+j*7+i*j*17+seed*13)%23)-11)));
 const u=alltr(board(C),3*D+1),m=alltr(C,D),z=[BigInt(D)];
 for(let l=1;l<u.length;l++)
  if(u[l]!==m.slice(1).reduce((x,y,k)=>x+c(k+1,l)*y,0n))throw Error("walk identity");
 for(let j=1;j<=D;j++){
  const l=3*j,k=BigInt(j);
  z[j]=u[l+1]-k*u[l]-z.slice(1).reduce((x,y,i)=>x+(c(i+1,l+1)-k*c(i+1,l))*y,0n);
  if(z[j]!==m[j])throw Error("integral inverse");
 }
}
const u=alltr(board([[3n,0n],[0n,-3n]]),7);
if((u[7]-2n*u[6])%27n!==18n||u[6]%27n!==0n)throw Error("3-adic witness");
```

# First actual ascent hit, balanced two-block cancellation and linear nonempty stocks

The two-even-block classifier and the [general affine join tariff](https://github.com/eliottcassidy2000/each-problem/commit/38ece629bcb7f4e46e07834a9e508fe19852f8c2) identify an entering edge at a prescribed all-odd ascent site. We sharpen the **first meeting** distinction and the cost of prescribed ternary valuation in the two-block class. A separate [linear multiblock compiler](https://github.com/eliottcassidy2000/each-problem/commit/9dba405c9ae525a5bdc1b1d0961e382a2848be6c) already gives a better unrestricted even-step constant; our multiblock variant has exactly ν nonempty even blocks, all intermediate odd blocks of length one and all prepended even block lengths odd.

Use the shortcut T and shifted coordinate z=x+1, where O:z→3z/2 and E:z→(z+1)/2. For a rival word
    O^a E^e O^c E^f O^b,
write S=3^c(2^e−1)+2^(c+e)(2^f−1), ν=v3(S), Q=S/3^ν.
Let x=2^t u−1 with 3∤u. Given t>ν, b=t−ν, and r>0, take a=r+ν−c≥1. The endpoint congruence is
    3^r | 2^(b+c+e+f) u−Q,
    y+1=2^a (2^(b+c+e+f)u−Q)/3^r.
For any sufficiently large positive odd u in the indicated residue class, the actual rival is positive and has the stated parity word by the inverse affine parity cylinder lemma. If r>(e+f)/log_2(3/2), then y<x: dropping the positive correction gives y+1<(x+1)2^(e+f)(2/3)^r<x+1. Its last even edge enters T^ν(x). This verifies physical legality and an earlier smaller incoming vertex, not forward descent of x.

## 1. A literal first-hit criterion for arbitrary even-block stocks

Let E be the sum of all even block lengths of any such construction, with the last even edge entering T^ν(x), ν≥1. If
    t−ν > E/log_2(3/2),
then this entry is the rival's **first visit to any marked ascent vertex T^j(x), 0≤j≤t**, not just a named fresh incoming edge.

Indeed run backwards from the join in the shifted coordinate. An inverse odd step shrinks by 2/3, and an inverse even step z→2z−1 increases by less than a factor two. So every rival site up to the last even entry has shifted value at most 2^E(T^ν(x)+1). The strict inequality places every such site below T^t(x)+1. If an earlier site equalled T^j(x) from the marked ascent, determinism forces odd steps until T^t(x) is reached. Since the rival still has a prescribed even step before the join, it would have had to reach T^t(x) before or at that even step, contradiction. The only alternative is meeting after the last even edge, which cannot precede the named entry. This is the useful first-hit vs subsequent return distinction; it requires the explicit height inequality, not just a congruence.

## 2. Two nonempty even blocks attain arbitrary valuation with O(3^(ν/2)) total even length

For every ν≥2 choose an integer c close to ν/2 with 1≤c<ν and set
    f=2v·3^(c−1),   v=1 for c even, v=2 for c odd.
By LTE, v3(2^f−1)=c and Q_f=(2^f−1)/3^c≡v mod3. Define U=1+2^c Q_f. Then U≡2 mod3, and
    S/3^c=2^e U−1.
For k=ν−c, solve 2^e U≡1 mod 3^k. Since 2 has order 2·3^(k−1) modulo 3^k (LTE), there is a unique odd residue class of e modulo that period. Among its three lifts modulo 2·3^k, exactly one has extra cancellation at 3^(k+1). Choose either of the other two positive e, at most 2·3^k. Then e is odd, both original summands have valuation c, and S has exact valuation ν. The cost e+f≤2·3^(ν−c)+4·3^(c−1)=O(3^(ν/2)); the earlier fixed c=e=1 family pays order 3^ν. This is not an optimal two-block cost claim.

## 3. Explicit all-nonempty linear stock

For ν=1 use the tail E^4, with S=15=3·5 and Q=5≡2 mod3. At valuation v let the tail have v−1 internal odd steps and S=3^v Q, Q≡2 mod3. Prepend E^e O, where e∈{1,3,5}. Relative to the same factoring convention, its correction obeys
    S_new=3^v(2^e−1)+2^(e+1)S
         =3^v[2^e(1+2Q)−1].
As 1+2Q≡2 mod3, precisely one e in {1,3,5} solves
    2^e(1+2Q)−1 ≡6 mod9.
Indeed the three odd powers of 2 give all three unit residues congruent to 2 modulo 3. Therefore Q_new=[2^e(1+2Q)−1]/3 is integral and again 2 mod3. This increments the exact valuation by one. Iterate until ν. The tail has ν nonempty even blocks of lengths in {1,3,5} except its terminal block of length 4, and ν−1 separating odd singleton steps. Total E≤5ν−1. The complete rival word is O^(r+1), the tail, then O^(t−ν).

For every ν choose t,r as in Parts 1–2, with E from the linear stock. For every sufficiently large positive odd u in the exact congruence class there is a smaller positive y that enters the marked all-odd x ascent **for the first time exactly at T^ν(x)**. Here t,r, total parity length, and the logarithm of the smallest constructed starts can all be bounded O(ν): the progression modulus is 3^r, and a positive admissible u of O(3^r) size suffices for positivity since Q/2^(b+C+E) is bounded by the finite affine correction (or use the explicit choice in the replay below with t sufficiently large). Infinitely many u satisfy it. This is an existential family of first joins, not an assertion for every x.

## Literal replay

Looped ν=1..30 with exact BigInt: checked the intended word bit by bit, all positive inequalities, the final equality and the first actual marked-ascent hit. For ν=30, E=101, t=204,r=174, first join after 305 rival steps, at marked depth30. The following is self-contained.
```js
function build(nu){let S=15n,Q=5n,es=[4],cs=[];for(let v=1;v<nu;v++){let e=[1,3,5].find(e=>((1n<<BigInt(e))*(1n+2n*Q)-1n)%9n===6n);if(!e)throw Error("no lift");Q=((1n<<BigInt(e))*(1n+2n*Q)-1n)/3n;
S=3n**BigInt(v)*((1n<<BigInt(e))-1n)+(1n<<BigInt(e+1))*S;es.unshift(e);cs.unshift(1);if(S!==3n**BigInt(v+1)*Q||Q%3n!==2n)throw Error("bad cancellation")}
return {nu,es,cs,E:es.reduce((a,b)=>a+b,0),Q}}
function inv(x,m){let a=x,b=m,u=1n,v=0n;while(b){let q=a/b;[a,b]=[b,a%b];[u,v]=[v,u-q*v]}if(a!==1n)throw Error("not unit");return (u%m+m)%m}
function trial(nu){let {es,cs,E,Q}=build(nu),C=cs.length,t=nu+1+Math.ceil(E/Math.log2(1.5)),r=1+Math.ceil(E/Math.log2(1.5)),a=r+nu-C,b=t-nu,mod=3n**BigInt(r),T=2n**BigInt(b+C+E),u=(Q*inv(T%mod,mod))%mod;if(!(u&1n))u+=mod;u+=2n*mod;
let x=2n**BigInt(t)*u-1n,y=(2n**BigInt(a)*(T*u-Q))/mod-1n;if(!(0n<y&&y<x))throw Error("not smaller");
let word="1".repeat(a)+es.map((e,i)=>"0".repeat(e)+(i+1<es.length?"1":"")).join("")+"1".repeat(b),p=y,marked=[];let v=x;for(let i=0;i<=t;i++){marked.push(v);v=v%2n?(3n*v+1n)/2n:v/2n}let first=-1,hit=-1;for(let i=0;i<word.length;i++){if(Number(p&1n)!==+word[i])throw Error("parity");p=p%2n?(3n*p+1n)/2n:p/2n;let j=marked.indexOf(p);if(j>=0&&first<0){first=i+1;hit=j}}
if(p!==marked[t]||hit!==nu||first!==a+E+C)throw Error("hit");return {nu,es,E,t,r,a,b,hit,first,xDigits:String(x).length}}

for(let nu=1;nu<=30;nu++)console.log(trial(nu));
```

Archive links: [Lucas/Mersenne chains](https://github.com/eliottcassidy2000/math/commit/3e81b8657650234674de4893aa3acfe6108a29ac) explain valuation ladders, [Cayley rapidity](https://github.com/eliottcassidy2000/math/commit/2be513d3d3b3aab90b85c76af0f7b88f3f681872) motivates the shifted multiplicative coordinate, and [aligned future-run distance](https://github.com/eliottcassidy2000/math/commit/a2b7168f3cd4e01d0aecf8cbea381b4e4fbb2ca8) separates marked physical return from apparent residue coalescence. The first-hit inequality supplies the literal height guard that the modular endpoint alone lacks.

# Five independent prime clocks in the nested reversal towers

The [dyadic/spectral construction](https://github.com/eliottcassidy2000/math/commit/7846f0b71e2de450c983398645b81aae22960455) extends to the odd primes 3,5,7,13. The point recalled from the [coprime-clock atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/coprime-clock-positive-semigroup.md) is to check that a factor used in one read is invisible to the other reads.

**Theorem.** For two induced-nested tournaments differing only by reversal of an old transitive core, independently prescribe the first spectral difference (any nondecreasing sequence of odd degrees ≥3) and the five exact valuations
    (v_2, v_3, v_5, v_7, v_13)(H_+−H_−)
at each stage, with every valuation nondecreasing and v_2≥1. At each stage one can still prescribe either next bit following any shared odd-start shortcut Collatz parity word of length v_2. This controls a difference of actual Hamiltonian counts, not the existence of counts p and 7p with p prime.

## The contact operations

Write P for the mirror-contact difference polynomial. Symmetric zero padding makes P(0)=0, so the path count gap is −P(2), and the first spectral difference has degree ord_1 P+2. Start at contact word 10 and pad at least once. There v_2 can be set to any positive value and all odd valuations start at zero.

If a reciprocal factor has coefficients in {−1,0,1}, constant term 1, and support points spaced by at least the old core length, multiply P by that factor using separated copies of the old word, complemented for each negative coefficient, and zero in the gaps. Since the support and signs are reciprocal, the new mirror difference is the exact product. The first copy is untouched, hence each operation preserves the previous boards as labeled induced subtournaments.

Symmetric zero padding by h adds only h to v_2. To raise the spectral first-change degree by two, use (1−q^A)(1−q^B), with A≥n, B≥A+n and A,B coprime to 6. Its support is separated and reciprocal. Both factors vanish simply at 1, and their values at 2 are units at 2,3,5,7,13 because the odd-prime orders of 2 are 2,4,3,12, respectively. This changes no valuation in the five-prime bank.

## The four odd-prime operations

For an increment u≥1 choose A large with v_p(A)=u−1 and the condition below.

| target prime p | reciprocal factor | condition |
|---:|---|---|
| 3 | 1+q^A | A odd |
| 5 | 1+q^(2A) | gcd(A,6)=1 |
| 7 | 1+q^A+q^(2A) | gcd(A,6)=1 |
| 13 | 1−q^(2A)+q^(4A) | gcd(A,6)=1 |

These factors are nonzero at q=1, so do not change the spectral order. At q=2 the selected valuation is exactly u. For 3 and 5 lift 2+1 and 4+1 by the odd exponent A. For 7 use (2^(3A)−1)/(2^A−1), applying odd-prime valuation lifting to (2³)^A−1 with unit denominator. For 13 use (2^(6A)+1)/(2^(2A)+1): the denominator is a unit, and 2^6+1=65 has one factor of 13. To recall the valuation identity, if p is an odd prime and p|v−1, a binomial expansion shows v_p(v^p−1)=v_p(v−1)+1; for exponents prime to p the same expansion gives no increase. Apply this also to −v when lifting an odd power plus one.

The other reads are units throughout. The 3 factor has 2^A with odd A and cannot hit −1 at any of the other three odd primes. The 5 factor has 2^(2A) with A coprime to 6, so cannot hit −1 at 3,7,13. The 7 factor has no zero at 3,5,13 by its two displays and those orders. For the 13 factor, at 3 and 5 its values reduce to 1 and 3 respectively; at 7, writing u₀=2^(2A) of order three, it reduces to −2u₀. All four factors are odd at 2.

## Retaining the Collatz prefix

The old tuning factors 1+2^h could accidentally raise an odd-prime valuation. Instead append identical ordinal blocks with H=11 and H=37: use transitive-core words 1100 and 101100, respectively. Both are coprime to all five primes. These values generate the odd units modulo any 2^k: 11 handles the class mod 4, while 37≡5 mod 8 and v_2(37^(2^j)−1)=j+2. Appending a common ordinal suffix therefore tunes the first count to any specified odd residue modulo 2^(v_2+1) without moving the five valuations or the first spectral discrepancy. The second count, differing by an odd multiple of 2^v_2, shares precisely the first v_2 Collatz parity bits and takes the other next bit. All claims here concern finite itineraries, not convergence.

## Replay

The exact sample rows give core length, first changed degree, (v_2,v_3,v_5,v_7,v_13), and both shortcut words.

```
[463,5,[3,1,2,1,0],"1001","1000"]
[18640,7,[4,2,2,1,2],"11011","11010"]
```

```js

const ps=[2n,3n,5n,7n,13n];
const vp=(u,p)=>{if(!u)throw Error("zero");let h=0;while(u%p===0n){u/=p;h++;}return h;};
function H(x){let a=0n,S=0n,N=0n;for(let i=0;i<x.length;i++){const b=BigInt(x[i]);if(!b){S+=a;if(i&&x[i-1]==="1")N++;}a=2n*a+b;}return 1n+S+N;}
function blocks(x,T){const n=x.length,y=Array(n+T.at(-1)[0]).fill("0");let end=0;
 for(const [s,u] of T){if(s<end)throw Error("overlap");for(let i=0;i<n;i++)y[s+i]=u===1?x[i]:x[i]==="0"?"1":"0";end=s+n;}
 return y.join("");
}
const good=a=>a%2&&a%3;
function spectral(x){let a=x.length;while(!good(a))a++;let b=a+x.length;while(!good(b))b++;return blocks(x,[[0,1],[a,-1],[b,-1],[a+b,1]]);}
function lift(x,p,u){let a=x.length;while(!(p===3?a%2:good(a))||vp(BigInt(a),BigInt(p))!==u-1)a++;
 return blocks(x,{3:[[0,1],[a,1]],5:[[0,1],[2*a,1]],7:[[0,1],[a,1],[2*a,1]],13:[[0,1],[2*a,-1],[4*a,1]]}[p]);
}
function par(a,t){let s="";for(let j=0;j<t;j++){const b=a%2n;s+=b;a=b?(3n*a+1n)/2n:a/2n;}return s;}
function bin(n,k){let z=1n;if(k>n)return 0n;for(let j=1;j<=k;j++)z=z*BigInt(n-j+1)/BigInt(j);return z;}
if(H("1100")!==11n||H("101100")!==37n)throw Error("blocks");
let x="10",V=[0,0,0,0,0],m=1n,d=1,out=[];
for(const [target,bits] of [[[3,1,2,1,0],"1001"],[[4,2,2,1,2],"11011"]]){
 x=spectral(x);d+=2;
 const z="0".repeat(target[0]-V[0]);x=z+x+z;
 for(let j=1;j<5;j++)if(target[j]>V[j])x=lift(x,Number(ps[j]),target[j]-V[j]);
 const y=[...x].reverse().join(""),a=H(x),b=H(y);
 let u=1n;while(par(u,bits.length)!==bits)u+=2n;
 if(((a*m)^u)&2n)m*=11n;
 for(let j=2;j<=target[0];j++)if(((a*m)^u)&(1n<<BigInt(j)))m*=37n**(2n**BigInt(j-2));
 const opposite=bits.slice(0,-1)+(bits.at(-1)==="0"?"1":"0");
 if(par(a*m,bits.length)!==bits||par(b*m,bits.length)!==opposite)throw Error("parity");
 const vals=ps.map(p=>vp((a-b)*m,p));if(vals.join()!==target.join())throw Error("valuation");
 for(let k=0;k<=d;k++){
  let c=0n;for(let i=0;i<x.length;i++)c+=BigInt(+x[i]-(+y[i]))*bin(i,k);
  if(Boolean(c)!==(k===d))throw Error("spectral");
 }
 out.push([x.length,d+2,vals,bits,opposite]);V=target;
}
console.log(JSON.stringify(out));

```

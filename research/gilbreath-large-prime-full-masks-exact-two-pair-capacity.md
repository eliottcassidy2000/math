# A large full-mask wheel holds exactly two clean forbidden pairs

For width eight with full continuations and no parallel background, a prime can witness three disjoint forbidden pairs without also killing a transversal **only at p∈{17,19,23,29}**. The exceptional primes here are exact for multiplication blocks with a freely marked hole set; the statement does not assert they all arise from a prescribed physical prefix. At **every p>4096**, exactly two disjoint forbidden pairs can be realized if the shared prefix may be extended. This improves the large-prime capacity three from the [two-moment veto](https://github.com/eliottcassidy2000/abstract-structures/blob/9137a364df09be391edb677983d75e8412929510/abstract-concepts/gilbreath-two-moments-rule-out-saturated-binary-transversals.md).

## Reduce three pairs to four intersections

Each of the eight maximal selections taking one endpoint from each of the three pairs must leave a distinct hole. On such a hole exactly one branch of every pair covers it. Thus the four exclusive intersections determined by the first two pairs must each have size at least two, even counting all wheel addresses and not just holes. Also every arm from one pair intersects both arms of any other pair.

Write A={1,…,8}. Normalize the first mark to 1. The other four marks apart from its mate lie in R=A/A, and the mate lies in R·R since it intersects a mark from R. For p>4096 all equalities used in the four intersections lift to rational equalities: a point from the mate block has numerator ≤512 and denominator ≤64; a point from an R block has numerator ≤64 and denominator ≤8; cross multiplying compares two positive integers at most 4096. Comparisons with the normalized block are even smaller. The rational scan below finds **no** quadruple with the required four intersections. For p≤4096 the modular scan additionally checks whether the last pair splits all four intersections into two private patterns. Primes ≤7 admit no minimal full-mask pair because a nonzero mark fills the entire wheel alone.

```js
const A=[1,2,3,4,5,6,7,8],D=840**2;
function run(p){
 const inv=new Int32Array(p||1);
 if(p){inv[1]=1;for(let i=2;i<p;i++)inv[i]=p-(Math.floor(p/i)*inv[p%i])%p;}
 const I=p?1:D,R=[...new Set(A.flatMap(i=>A.map(j=>p?i*inv[j]%p:D*i/j)))];
 const B=[...new Set(R.flatMap(i=>R.map(j=>p?i*j%p:i*j/D)))].filter(x=>x!==I);
 const tile=x=>new Set(A.map(i=>p?i*x%p:i*x));
 const H=new Map([...new Set([...R,...B])].map(x=>[x,tile(x)])),X=H.get(I);
 let four=0;
 for(const b of B){
  const Y=H.get(b),P=R.filter(c=>c!==I&&c!==b&&[...H.get(c)].some(x=>Y.has(x)));
  const X0=[...X].filter(x=>!Y.has(x)),Y0=[...Y].filter(x=>!X.has(x));
  if(Math.min(X0.length,Y0.length)<4)continue;
  for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++){
   const c=H.get(P[i]),d=H.get(P[j]);
   const G=[X0.filter(x=>c.has(x)&&!d.has(x)),X0.filter(x=>d.has(x)&&!c.has(x)),
            Y0.filter(x=>c.has(x)&&!d.has(x)),Y0.filter(x=>d.has(x)&&!c.has(x))];
   if(G.some(g=>g.length<2))continue;four++;
   for(let k=0;k<P.length;k++)if(k!==i&&k!==j)
    for(let l=k+1;l<P.length;l++)if(l!==i&&l!==j){
      const e=H.get(P[k]),f=H.get(P[l]);
      if(G.every(g=>g.some(x=>e.has(x)&&!f.has(x))&&g.some(x=>f.has(x)&&!e.has(x))))
       return [four,true];
    }
  }
 }
 return [four,false];
}
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
if(run(0)[0])throw Error("rational quadruple");
const wins=[];for(let p=11;p<=4096;p++)if(prime(p)&&run(p)[1])wins.push(p);
if(String(wins)!=="17,19,23,29")throw Error(wins);
```

## Sharp at two for large primes

Use pairs of marks (2,1) and (3,5) with H={12,10,3,5}. Their traces on H are respectively {12,10}, {3,5}, {12,3}, {10,5}. Exactly the two named pairs are forbidden. With the original frozen stem centered at its exit, these four small positive holes are untouched for p>4096. To prepare a common longer stem visiting every other address, any x outside H may be reached on a full block x/i times A avoiding H. If no x/i is safe, x belongs to H·A/A. A finite rational check shows there is no such x outside H:
```js
const D=840**2,A=[1,2,3,4,5,6,7,8],S=new Set([3,5,10,12].map(x=>x*D));
const candidates=[...new Set([...S].flatMap(h=>A.flatMap(i=>A.map(j=>h*i/j))))];
if(candidates.some(x=>!S.has(x)&&A.every(i=>A.some(j=>S.has(x*j/i)))))throw Error("blocked");
```
The same check lifts mod p>4096: after canceling common denominators any comparison is between h·i·j and h'·i'·j', each at most 768. Use the [forward/reverse loops](https://github.com/eliottcassidy2000/math/blob/c78a4b56a1b1799ca666a905d05133e29e37ab09/research/gilbreath-admissibility-complex-universal-without-background-branches.md) to lay those blocks into the stem, returning to the seam on p. At every other wheel all added blocks can be parked by CRT, increasing actual marks to preserve the local first hits. This realizes the pair pattern on one prime with no parallel backgrounds.

In particular J disjoint forbidden full-mask pairs require at least J/2−O(1) witnessing primes. If the common prefix has L gaps, a pair can fail only on primes ≤L+17 by cardinality, so the prime number theorem gives the leading lower bound L≥(1/2−o(1))J log J for this full-mask model. The matching leading constant for physical prefix length is still open. These are synthetic wheel statements, not consecutive-prime claims.

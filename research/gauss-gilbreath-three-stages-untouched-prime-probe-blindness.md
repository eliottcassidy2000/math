# Three successive completely prime-probe-blind states on unedited two-site windows

Extends [Littlewood's conditional one-state translates](./littlewood-gilbreath-prime-probe-blindness-conditional-translates.md) and the [two-state witnessed blindness](./gilbreath-untouched-two-stages-complete-prime-blindness.md). These consecutive-prime lists each have two old gaps and three subsequent gaps:
```
1061969 1061993 1062001 1062013 1062031 1062073
927533 927541 927557 927569 927587 927629
```
The old local fronts at the third prime of each list are respectively (4,8) and (8,4). Both actual streams then append half-gaps (6,9,21). They have the same first-cooling report on each actual append: none, depth 1, none (zero-based). More strongly, **before each of these three appends**, every hypothetical separating half-gap proposes a composite at both current bases.

The following tables list each state pair and triples (separating half-gap, prime divisor of first proposed label, prime divisor of second).
```
4,8 | 8,4 : (3,17,7) (4,3,5) (5,37,3) (7,3,17) (8,11,3) (9,7,5)
6,2,6 | 6,2,2 : (1,3,17) (2,11,3) (10,3,13) (11,5,3) (13,3,5) (14,17,3) (15,19,19)
9,3,1,5 | 9,3,1,1 : (1,3,13) (17,5,3) (18,29,29) (19,3,5)
```
After the third common append, the rows still differ: (21,12,9,8,3) versus (21,12,9,8,7). At that point complete blindness is gone: the half-gap 12 separates and proposes the prime 927653 at the second base (at the first base it proposes a multiple of 907). Thus identical actual reports did not imply identical states.

There are 190 distinct composite guards: all other integers inside the two spanned intervals, plus every separating label at the three stages. Their least prime divisors generate the following modulus:
```
2 3 5 7 11 13 17 19 23 29 31 37 41 43 47 59 73 89 97 107 109 113 139 151 239 251 263 271 281 439 769 977
M=250612518767351880398946082807055466422718166055807190390
```
For translations by Mj, all guards remain composite and all twelve required prime forms are admissible: every prime at most 12 divides M, none of M's prime divisors divides a required constant, and every other prime sees at most twelve forbidden residue classes. Thus Dickson implies arbitrarily late repeats of this three-stage local blindness without omissions or scaling. It does not prove unconditional recurrence or anything about the full wall from 2.

## Minimal replay
```js
const P=[[1061969,1061993,1062001,1062013,1062031,1062073],[927533,927541,927557,927569,927587,927629]];
const D=(n)=>{if(n%2===0)return 2;for(let p=3;p*p<=n;p+=2)if(n%p===0)return p;return n;};
function add(a,h){let b=[h];for(const x of a)b.push(h=Math.abs(h-x));return b;}
function first(a,h){for(let j=0;j<a.length;j++){h=Math.abs(h-a[j]);if(a[j]>=2&&h<=1)return j;}return -1;}
const G=new Set();
for(const p of P){
 if(p.some(x=>D(x)!==x))throw Error("marked composite");
 for(let i=p[0]+1;i<p[5];i++)if(!p.includes(i)){if(D(i)===i)throw Error("window omission");G.add(i);}
}
let X=P.map(p=>add(add([],(p[1]-p[0])/2),(p[2]-p[1])/2));
for(let t=0;t<3;t++){
 const [a,b]=X, hi=1+Math.max(a.reduce((s,x)=>s+x,0), b.reduce((s,x)=>s+x,0));
 let k=0;
 for(let h=1;h<=hi;h++)if(first(a,h)!==first(b,h)){
  k++;for(const p of P){const x=p[t+2]+2*h;if(D(x)===x)throw Error("visible");G.add(x);}
 }
 const feed=P.map(p=>(p[t+3]-p[t+2])/2);
 if(feed[0]!==feed[1]||k!==[6,7,4][t])throw Error("stage");
 X=X.map((a,j)=>add(a,feed[j]));
}
const M=[...new Set([...G].map(D))].reduce((s,p)=>s*BigInt(p),1n);
if(G.size!==190||M.toString()!=="250612518767351880398946082807055466422718166055807190390"||D(927653)!==927653||first(X[0],12)===first(X[1],12))throw Error("certificate");
```

Archive lenses: successive composite-guard wheels, the named two-tape reflection state, and the distinction between a single observed merger and permanent synchronization.
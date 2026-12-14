# The first adaptive quadratic-character information gap occurs at 61

[Euler's adaptive digit formula](https://github.com/eliottcassidy2000/abstract-structures/commit/cf5f61180b2271932322648ca4b3098a4081b160) asks whether the information lower bound is ever strict. Yes: the exact one-digit adaptive cost is **A(61)=6**, not 5. It is the first prime with a gap, and the only one among odd primes through 257. This is the same ternary quadratic-character read as in the [fixed-bank theorem](https://github.com/eliottcassidy2000/math/commit/ec1a04f0a705cf05b55454b4edeb9ec9d4b7b332). Since 61≡1 mod 4, the first obstruction is a Paley **graph**, not a Paley tournament.

A query centered at z gives χ(x−z), with the zero branch determining x. Consequently d remaining queries handle at most 2^(d+1)−1 candidates. When a set has this maximum size, a winning first query must be at a candidate and must split the other candidates into two equal maximal sets. This supplies a small certificate at 61, avoiding the need to inspect all decision trees.

## Local obstruction at saturation

Translate the first query to zero. By multiplication by a nonsquare, the two nonzero branches are equivalent, so retain the 30 squares S. A second query centered at zero is useless. Multiplication by squares preserves S, so only centers 1 and 2 need be considered: 1 represents the square centers, and 2 the nonsquare centers. At 1 the nonzero branches have sizes 14 and 15; at 2 both are 15. In a five-query plan these 15-sets would each need depth three, precisely their information limit.

For each such set, these are **all** centers giving a 7/7 split. The last column gives whether the two 7-sets (positive then negative) admit their own perfect depth-two trees; the tests for a 7-set and a 3-set apply the same balanced recursion:

| Second center | 15-branch sign | Balanced centers inside the 15-set | Outcomes for all four centers |
|---:|:---:|:---|:---:|
| 1 | − | 9, 12, 34, 56 | (yes, no) |
| 2 | + | 15, 22, 41, 48 | (no, yes) |
| 2 | − | 12, 39, 45, 56 | (no, yes) |

There is no winning balanced center. Thus both types of second query fail at depth five. The small certificate can be regenerated directly:

```js
const p=61,mod=z=>(z%p+p)%p, qr=new Set(Array.from({length:30},(_,x)=>(x+1)**2%p));
const L=(x,z)=>x===z?0:qr.has(mod(x-z))?1:-1;
const S=[...qr].sort((a,b)=>a-b),branches=(P,z)=>[1,-1].map(sign=>P.filter(x=>L(x,z)===sign));
function perfect(P){
 if(P.length===1)return true;
 return P.some(z=>{const [U,V]=branches(P,z);return U.length===V.length&&perfect(U)&&perfect(V);});
}
for(let z of [1,2])for(let B of branches(S,z))if(B.length===15){
 console.log({z,B,balanced:B.flatMap(w=>{let [U,V]=branches(B,w);return U.length===V.length?[[w,+perfect(U),+perfect(V)]]:[];})});
}
```

## Independent complete recurrence and the upper bound

For any candidate set S with |S|>1, a depth-d strategy exists iff some query has both sign children solvable at depth d−1. The zero child is always solved. Prune children exceeding the capacity 2^d−1; order the other query options by branch size only for speed. Translation and nonsquare scaling let the replay fix the root and test just its square branch. The exact recursion finds a depth-six strategy at 61 and tests the information bound at every smaller odd prime (also through 257). Thus in the independent-shift Tate model the complete level 61^j needs 6j adaptive shifts by the cited digit theorem. There is no claim about linked charts, noisy probes or larger Paley tournament exceptions.

```js
function solve(p,extra=0){
 const P=[],Q=[],pcache=new Map();
 function pop(x){if(pcache.has(x))return pcache.get(x);let s=0,a=x;while(a){a&=a-1n;s++}if(pcache.size<1e6)pcache.set(x,s);return s;}
 const sq=new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p));
 for(let y=0;y<p;y++){let a=0n,b=0n;for(let x=0;x<p;x++){
 const v=(x+y)%p;if(v){if(sq.has(v))a|=1n<<BigInt(x);else b|=1n<<BigInt(x)}
 }P.push(a);Q.push(b);}
 const fail=new Map();let calls=0;
 const go=(S,n,d)=>{
 if(n<=1)return true;if(n>2**(d+1)-1||d===0)return false;
 if((fail.get(S)||0)>=d)return false;calls++;
 const cap=2**d-1,A=[];
 for(let y=0;y<p;y++){
 let a=S&P[y],b=S&Q[y],na=pop(a),nb=pop(b);
 if(na>cap||nb>cap)continue;
 if(nb>na){[a,b]=[b,a];[na,nb]=[nb,na];}
 A.push([a,b,na,nb]);
 }
 A.sort((a,b)=>a[2]-b[2]||a[3]-b[3]);
 for(const [a,b,na,nb] of A)if(go(a,na,d-1)&&go(b,nb,d-1))return true;
 fail.set(S,d);return false;
 };
 const k=Math.floor(Math.log2(p))+extra, n=(p-1)/2;
 // Translation fixes the root query; scaling by a nonsquare interchanges its subtrees.
 return [p,k,go(P[0],n,k-1),calls];
}
const prime=x=>x>1&&Array.from({length:Math.floor(Math.sqrt(x))-1},(_,i)=>i+2).every(q=>x%q!==0);
const failures=[];
for(let p=3;p<=257;p+=2)if(prime(p)&&!solve(p)[2])failures.push(p);
if(failures.join()!=="61"||!solve(61,1)[2])throw Error(failures);
console.log({failures, upper61:solve(61,1)});
```

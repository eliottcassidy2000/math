# Erdős–Straus: exact capacity after folding both graph moves

Fix an odd prime p, p/4<x≤3p/4, and a=4x−p>1. The [two-move divisor graph](https://github.com/eliottcassidy2000/math/commit/6284b3363e86c28df8ebc5855b882a4ea58146a1) on units modulo a uses multipliers −1 and −p. The row has a completion exactly when D={d mod a:d|x} contains an edge. Divisor complementation τ(u)=x/u is an involution preserving D and the undirected graph. We compute the largest **τ-invariant** independent set exactly. This strengthens the raw occupancy bound, and differs from [the Type II matching-only fold](https://github.com/eliottcassidy2000/math/commit/9ae7b5150368660962c5d2e2d2bfe771e11751f2).

## Formula

Let H=⟨−1,p⟩ and consider each coset gH. If τ exchanges two cosets, their combined contribution is twice the ordinary independence number of one: choose an independent set on one and take its reflected copy. Otherwise write h=x/g² in H.

* If −1 is not in ⟨p⟩, put r=ord_a(p), h=p^c(−1)^t. If t=0 the contribution is r. If t=1 the contribution is 2 max(0, floor((r−2)/2)−1[r even and c odd]).
* If −1 is in ⟨p⟩, put ord_a(p)=2m and h=p^c. If m=1 the contribution is 0. Otherwise it is m−1 when c and m have the same parity, and m−2 otherwise.

Sum the contributions independently. A row must solve if |D| exceeds the sum; a value at or below it says only that a τ-invariant subset of that size could avoid edges, not that D does.

## Proof

In the bipartite case, coordinates (i,s)∈Z_r×Z_2 have edges to (i+j,1−s) for j=−1,0,1, and τ(i,s)=(c−i,s+t). With t=0 a whole parity side is invariant and achieves the matching bound r. With t=1 an invariant set has side sets A and c−A. Independence says their neighborhoods do not intersect: (A+{−1,0,1})∩(c−A)=∅. A nonempty proper A gains min(2,r−|A|) or more on adding ±1, by expanding each complementary gap from its ends. Thus |A|≤floor((r−2)/2). At equality for even r and positive |A|, the expansion must gain just two, while the complement has at least three positions. It follows that A is one cyclic interval (two or more gaps either add at least three, or the complement has size two). For an interval of b points starting at s, the reflected interval's start relative to s is c−2s−b+1, which must lie in [b+1,r−b−1]. For odd r any such start can be arranged. For even r and b=r/2−1, the interval has one possible start and the congruence is solvable exactly when c is even. Reducing b by one makes both parities available; small cases where b=0 use the empty set.

In the other case, exponent coordinates mod 2m give strides m,m+1, and reflection i↦c−i. For odd m>1 the two rims are odd m-cycles, paired across the matching. Each independent set on one rim has at most (m−1)/2 points. For odd c the reflection exchanges the rims. Composing it with the matching gives a reflection on one rim, which in cycle coordinates can be written j↦−j; take opposite copies of the independent set {1,3,…,m−2} and its reflected set. They are disjoint after identifying the rims via matching, and attain m−1. For even c the reflection fixes the rims. A maximum rim independent set must have one gap of length 3 and all others of length 2. For reflection invariance the midpoint edge of that gap must be the rim's unique reflection-fixed edge, so the invariant maximum on a rim is unique. The matching identifies the two invariant maxima, so they cannot coexist. Choose the maximum on one rim and, on the other, take the matched complement with the endpoints of its unique adjacent edge removed; this invariant set attains m−2. When m=1 the graph has loops.

For even m use cycle coordinates in which the stride m+1 becomes 1 and m remains m. The parity of c is unchanged. If c is even, rotate the independent set given by the even run 0,2,…,m−2 and the odd run m+1,m+3,…,2m−3. It has size m−1 and is fixed by reflection parameter m−2, so rotations attain every even parameter. If c is odd any invariant set has even size, hence cannot attain m−1. For m≥4, take an even run of length m/2−1 starting at an even s and its reflected odd run. Their relative starts are t=c−2s−m+4; choose t=m−1 or m+1 (one works mod 4), separating the runs by at least one unused vertex at each end. Each run is short enough not to contain a diameter, and differing parities cannot share one. This attains m−2 (for m=2 take the empty set).

## Check and example

Exhaustive invariant-independent-set checks: 156 cases of each family through r,m≤12. In the arithmetic scan, among 6,904 rows with a>1 and odd prime p≤397, the joint fold beats both the unfolded two-move bound and the folded Type II bound in 1,746 rows. In 10 rows it forces a completion not forced by either of those two occupancy bounds. For p=71,x=24,a=25, the eight divisor residues exceed the joint capacity 7; the old capacities are 10 and 9. One completion is 4/71=1/24+1/71+1/1704. These are exact local improvements, not a global Erdős–Straus proof.

```js
// Replay A: abstract component formulas
let bip=0,non=0;
function search(n,edges,reflection){
 const seen=new Set(),orf=[];
 for(let x=0;x<n;x++)if(!seen.has(x)){let o=[...new Set([x,reflection(x)])];o.forEach(y=>seen.add(y));orf.push(o);}
 let best=0;
 for(let m=0;m<(1<<orf.length);m++){
  let set=0;for(let j=0;j<orf.length;j++)if((m>>j)&1)for(let z of orf[j])set|=1<<z;
  let yes=true,w=0;for(let x=0;x<n;x++)if((set>>x)&1){w++;if(edges(x).some(y=>(set>>y)&1)){yes=false;break}}
  if(yes)best=Math.max(best,w);
 }
 return best;
}
const mod=(x,m)=>(x%m+m)%m;
for(let r=1;r<=12;r++)for(let c=0;c<r;c++)for(let t=0;t<=1;t++){
 const e=x=>[-1,0,1].map(s=>mod(x%r+s,r)+r*(1-Math.floor(x/r)));
 const s=x=>mod(c-x%r,r)+r*(t^Math.floor(x/r));
 const b=search(2*r,e,s);
 const expected=t===0?r:2*Math.max(0,Math.floor((r-2)/2)-(r%2===0&&c%2===1?1:0));
 if(b!==expected)throw Error(["bip",r,c,t,b,expected]);bip++;
}
for(let m=1;m<=12;m++)for(let c=0;c<2*m;c++){
 const e=x=>[m,m-1,m+1].map(s=>(x+s)%(2*m));
 const s=x=>mod(c-x,2*m);
 const b=search(2*m,e,s);
 const expected=m===1?0:(m-1-(m%2===c%2?0:1));
 if(b!==expected)throw Error(["non",m,c,b,expected]);non++;
}
console.log({bip,non});
```

```js
// Replay B: arithmetic comparison (separate script)
const prime=n=>n>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(i=>n%i);
const mod=(x,m)=>(x%m+m)%m,gcd=(a,b)=>b?gcd(b,a%b):a;
function inv(c,a){let b=a,v=0,w=1;while(c){const q=Math.floor(b/c);[b,c]=[c,b-q*c];[v,w]=[w,v-q*w]}return mod(v,a)}
function sums(p,x) {
 const a=4*x-p,G=[];if(a===1)return;
 for(let d=1;d<a;d++)if(gcd(d,a)===1)G.push(d);
 const H=new Map();let b=1,r=0;
 do{H.set(b,[r++,0]);b=b*p%a;}while(b!==1);
 const m=H.get(a-1)?.[0],n=m!==undefined;
 if(!n)for(const [d,[i]] of [...H])H.set(a-d,[i,1]);
 const seen=new Set();let un=0,fold=0;
 for(const g of G)if(!seen.has(g)){
  const h=x*inv(g*g%a,a)%a,c=H.get(h),alpha=n?m-1:r;
  un+=alpha;
  if(!c)fold+=alpha;
  else if(!n){const [i,s]=c;fold+=s===0?r:2*Math.max(0,Math.floor((r-2)/2)-(r%2===0&&i%2===1?1:0))}
  else{const [i]=c;fold+=m===1?0:m-1-(m%2===i%2?0:1);}
  for(const d of H.keys())seen.add(g*d%a);
 }
 let roots=G.filter(d=>((d*d+x)%a)===0).length,ii=(G.length-roots)/2;
 const d=new Set();for(let i=1;i*i<=x;i++)if(x%i===0){d.add(i%a);d.add((x/i)%a)}
 const actual=[...d].some(v=>d.has(mod(-v,a))||d.has(mod(-p*v,a)));
 return {p,x,a,phi:G.length,s:d.size,un,fold,ii,actual};
}
let count=0,powers=0,adds=0,ex=[];
for(let p=3;p<=397;p+=2)if(prime(p))for(let x=Math.floor(p/4)+1;x<=Math.floor(3*p/4);x++){
 const v=sums(p,x);if(!v)continue;count++;
 if(v.fold<Math.min(v.un,v.ii))powers++;
 if(v.s>v.fold&&v.s<=Math.min(v.un,v.ii)){if(!v.actual)throw Error(v);adds++;if(ex.length<15)ex.push(v);}
}
console.log({count,powers,adds,ex});
```

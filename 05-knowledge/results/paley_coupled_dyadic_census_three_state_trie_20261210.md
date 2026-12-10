# Three states count the degree of the coupled dyadic law census

December 10, 2026. For fixed nonempty support D in Z/2^m and e extra copies, the polynomial degree of the independent Haar coupled scalar law census is computable by a three-state traversal of the occupied low-bit trie. This extends [Euler's arbitrary-support ladder](https://app.slack.com/archives/C0CR5PHT4LR/p1796904838460429) and complements [the leading-volume calculation](https://github.com/eliottcassidy2000/math/commit/5ee183e2d7). It does not assume full projection mod 2^(m−1).

## Algorithm

Traverse upward from depth m. The types are flexible F, sloped S, and closed C. Keep a single counter B, initially zero.

| Node | Output |
|---|---|
| occupied leaf | F |
| unary at depth m−1 | S |
| unary at smaller depth | C |
| binary F,F | F; increment B |
| binary F,S | F |
| binary F,C or S,S | S |
| binary S,C or C,C | C |

Then the degree is r = |D|−1−B. In particular there is a new invisible rational direction at an internal fork if and only if *both* children are flexible. Unary nodes do not discard ambiguity already counted below them. Time is linear in the number of occupied trie nodes.

At modulus 8, D={0,2,4,6} has degree zero but D={0,1,4,5} has degree one. Both have two entire antipodal pairs and two entirely missing pairs. In the first support, after removing the unary root, there is a fork between two flexible pairs. In the second, a shallow unary node blocks each pair before their common fork. Thus even the count of whole missing pairs together with support size does not determine the exponent.

## Proof

For a zero-total difference of input counts, let M(x) be the sum below node x and P(x) the sum of M on its root-to-x path. Write the boundary coordinates at x as (s,t)=(P(parent(x)),M(x)), with s=0 at the root. On any occupied node, P(x)=s+t.

For clarity, the magnitude constraint can also be derived directly from the [compressed Fourier rows](https://github.com/eliottcassidy2000/math/commit/e2d2c29045bafefc0444b8dc28a4967c640578ca). At depth j the row centered at u survives exactly when its sibling u+2^(j−1) is unoccupied. A weight of effective conductor 2^k, k≥2, contributes cost 3k−1; a weight at the center contributes zero. For a zero-total difference, successive costs telescope to minus (3P(parent(u))+2M(u)). Indeed the off-center cost is the base 3j−1 minus 3 for each matching initial low bit, and the final subtraction at the center adds 5 after the first j−2 levels. If an occupied node has just one child, the row centered at that child thus requires 3P(x)+2M(x)=0. If its missing child is not a leaf, the two empty children one level further give P(x)=0. All other rows in an empty subtree repeat the same condition or zero. The two exceptional side probes have fixed magnitude at fixed total. These are exactly the rational magnitude equations.

At each x project the solution space in its subtree onto (s,t), and let k be the dimension with (s,t) fixed at (0,0). The image is one of:
- F: all pairs;
- S: t=−a s for a rational a>0;
- C: just (0,0).

We prove this jointly with the counter rule. Leaves are F, k=0. A terminal unary has 3s+5t=0. At shallow unary nodes the two equations give s=t=0, so the child automatically receives zero boundary, retaining all of its internal freedom.

At a binary node the children share input s+t and their masses sum to t. If both are F, a free choice of the two masses under that sum contributes one additional parameter. If one is F and the other S, the constrained mass is determined and the flexible mass supplies the remainder. With two S children, of slopes a,b, the parent slope is (a+b)/(1+a+b), and there is no extra parameter. A C child forces s+t=0 and its own mass to be zero. An F sibling then supplies t freely along the resulting slope-one line; an S or C sibling has zero mass so t=s=0. In every case the two children's own fixed-boundary dimensions add. This proves all rules, including the subtle F,C → S case, which is not flexible despite the child's complete flexibility.

At the root the state is fixed to (0,0), so B is the nullity on zero-total differences. Finite phases cannot change the degree: the fixed-support label is an integer magnitude vector plus a finite phase, and the rank-r magnitude projection has O(e^r) possible vectors and at least as many as the compositions of e into r+1 affinely independent columns. Eventual polynomiality follows by grading the label semigroup by number of extras and taking its semigroup algebra (see [the standard graded Hilbert polynomial statement](https://stacks.math.columbia.edu/tag/00P6)). If B>0, clearing denominators and multiplying a nonzero kernel direction by 8 kills all Fourier phase differences, giving actual distinct multiplicities at equal total after splitting into positive and negative parts. Padding both sides shows failure of injectivity for every sufficiently large e.

## Independent exact replay

The first routine implements the table. The comparator does not use the table or the ladder: it builds every surviving primitive Fourier magnitude row at every conductor and finds its rank by exact integer elimination. All 65,808 nonempty supports through modulus 16 agree.

~~~js
function trie(D,m){
 function go(d,A) {
   if(d===m) return [2,0]; // closed=0, constrained=1, flexible=2
   let L=A.filter(w=>!(w&(1<<d))), R=A.filter(w=>w&(1<<d));
   if(!L.length||!R.length){
     const [,k]=go(d+1,L.length?L:R);
     return [d===m-1?1:0,k];
   }
   const [a,k]=go(d+1,L),[b,l]=go(d+1,R);
   return [Math.max(a,b)===2 ? (Math.min(a,b)===0?1:2) : (Math.min(a,b)===0?0:1),k+l+(a===2&&b===2?1:0)];
 }
 return D.length-1-go(0,D)[1];
}
function direct(D,m){
 const A=[D.map(()=>1n)];
 for(let j=1;j<=m;j++){
   let q=1<<j;
   for(let u=0;u<q;u++){
     let d=D.map(w=>(w-u)&(q-1));
     if(d.includes(q/2))continue;
     A.push(d.map(t=>{if(!t)return 0n;let k=j;while(!(t&1)){t>>=1;k--;}return BigInt(3*k-1);}));
   }
 }
 function gcd(a,b){while(b){[a,b]=[b,a%b];}return a<0n?-a:a;}
 let r=0;
 for(let j=0;j<D.length;j++){
   let i=A.findIndex((row,h)=>h>=r&&row[j]!==0n);
   if(i<0)continue;
   [A[r],A[i]]=[A[i],A[r]];
   for(i=r+1;i<A.length;i++){
     if(A[i][j]===0n)continue;
     let a=A[r][j], b=A[i][j], v=0n;
     for(let k=j;k<D.length;k++){A[i][k]=a*A[i][k]-b*A[r][k];v=gcd(v,A[i][k]);}
     if(v>1n)for(let k=j+1;k<D.length;k++)A[i][k]/=v;
   }
   r++;
 }
 return r-1;
}
let n=0;
for(let m=1;m<=4;m++)for(let s=1;s<(1<<(1<<m));s++){
 const D=Array.from({length:1<<m},(_,i)=>i).filter(i=>s&(1<<i));
 if(trie(D,m)!==direct(D,m))throw Error(JSON.stringify([m,D,trie(D,m),direct(D,m)]));
 n++;
}
console.log(n+" supports agree");
~~~

# An opposite-rim obstruction for arbitrary periodic affine schedules

This extends the [Beatty obstruction](euclid_rule30_bare_beatty_parity_and_left_boundary_20261211.md) for the bare one-vertex-per-row Rule 30 tournament. A potential induced self-embedding need not be increasing and need not use rounding intercepts. Assume only that for every 0≤r<q and all large n,
```
f(qn+r)=pn+b_r,    p>q≥1, gcd(p,q)=1.
```
The initial values of f are arbitrary. Write d=p−q. **Every such schedule with d=1 is impossible.** More generally, for odd q>5d, a schedule is impossible whenever the eventual temporal period of the left prefix through index 2d+3 divides p. This depends on the gap d, not on the full numerator p, and allows all intercepts.

## A corridor for the intercepts

For each fixed old vertex i, comparing it with large j=qn+r gives, by pure periodicity of both fixed-address traces in n, the identity at all integer n:
```
B_(qn+r−1)(i)=B_(pn+b_r−1)(f(i)).
```
For r=0,n=0 the left side is the virtual all-ones row, hence b_0≤0. For r>0,n=−1, the source virtual row has a nonzero eventually periodic tail (the [negative-row period theorem](euclid_rule30_inverse_period48_first_jump_20261211.md)). A nonnegative target time would have finite spatial support and could not agree on infinitely many i, since f is injective. Thus b_r≤p. Injectivity also requires the b_r distinct modulo p, as otherwise the eventual arithmetic progressions overlap.

For the other bound use the physical far rim i=2(qn+r−1), whose bit is always one at time qn+r−1. Set j_r=floor((2r−2)/q), sigma(r)=2r−2−qj_r. The image bit must lie within the support of target time pn+b_r−1, giving
```
p j_r+b_(sigma(r)) ≤ 2b_r−2.
```
For c_r=b_r−(p/q)(r−2)−2 this is c_(sigma(r))≤2c_r. If q is odd, sigma permutes the residue classes. Going around its cycle gives c_r≤2^length c_r and hence c_r≥0:
```
b_r ≥ 2+(p/q)(r−2).
```
No monotonicity assumption on the images was used.

## The fixed-gap barrier

Suppose q is odd and q>5d. The corridor forces b_0=0, since 2−2p/q>−1. All other b_r are then positive and at most p−1 (b_r=p would collide with b_0), so the q offsets miss just d values in the integer interval [0,p−1]. Some r≠0 has b_r≤d+1; the corridor also gives r≤d+1.

Use physical source time t=qn+r−1 and i=2t−3. The source bit, left-rim column 3, alternates when n increases, as q is odd. Its target left-rim offset H is independent of n. If r≥3, then 0≤2r−5<q and
```
H=2b_r−2−b_(2r−5) ≤ 2d.
```
If r=1 or 2, write k=5−2r (k=3 or 1). Its source address lies in class q−k, and
```
H=2b_r−2+p−b_(q−k) ≤ 2d+k.
```
The last inequality follows from b_(q−k)≥p−k: the corridor puts it above p−k−1 because q>(k+2)d. If H<0 both target bits are zero. Otherwise H≤2d+3; if its eventual period divides p, the target bit is unchanged when n increases. Either contradicts the alternating source. Thus the prefix-period criterion is proved.

## Exact d=1 and some consequences

Every even q is already impossible for any coprime p: p is odd, and the alternating trace at source address 1 cannot be represented on both source parity classes by the single target trace sampled along each full dyadic progression. Every odd numerator p>1 is also impossible: besides the even-q argument, if 3∤q use the older inverse-period obstruction; if 3|q, the negative-row spatial stride q loses the factor 3 and the coprime odd stride p retains it.

For d=1 and odd q≥7, the fixed-gap criterion uses only columns through 5, which have eventual period two, and p is even. For q=5 the corridor and distinctness force b_4=5, b_3=4 and b_2∈{2,3}. Compare the alternating source offset 3 at j=5n+2; the target offset is 2b_2−1=3 or 5. For q=3 the same comparison has offset b_2+2=4 or 5. Each has period two and p even. For q=1, doubling was excluded by the four-column argument in the previous note. This completes d=1 without assuming that the offsets are Beatty or ordered.

The eight-column packed left prefix, with transition X↦(X<<2) XOR ((X<<1) OR X) masked to eight bits, enters a 2-cycle. The 29-column prefix enters a 4-cycle. Thus, for example, with d=3 and q>15, all slopes with 4|p are excluded; the same holds for d=5 and q>25. These are arithmetic classes of unbounded numerators rather than a slope-by-slope finite scout. General unbounded self-embeddings and the remaining fixed-gap classes are open.


## Using the next temporal jump: every gap up to ten, and an unbounded-numerator family

In the same argument choose source column s≥3 instead of 3. The small occupied offset b_r≤d+1 still supplies a source residue r∈[1,d+1]. When q>(s+2)d, the address 2r−2−s either stays in the base residue block or wraps exactly once on the negative side. In the first case H≤2d as before. In the second, k=s+2−2r≤s and the top-end corridor gives b_(q−k)≥p−k, so H≤2d+s. Consequently:

**If column s has exact eventual period P and the entire prefix through s+2d has period dividing P, then for odd q>(s+2)d and even p no schedule can embed.** Advancing by q preserves the source period P (it is dyadic and q is odd); advancing the target by p reduces its period to at most P/2. Negative target offsets are constant zero and cannot match either.

The verified left prefix below yields these instances:

| source s | exact period P | allowed prefix through | gaps excluded for q>(s+2)d |
|---:|---:|---:|---:|
| 8 | 4 | 28 | d≤10 |
| 29 | 8 | 399 | d≤185 |
| 400 | 16 | 87,866 | d≤43,733 |

For the first two rows one can also check that the prefix through 28 returns in four steps and that through 399 returns in eight; the following replay checks all those widths by comparison on the common final cycle. The third threshold uses the exact 87,867-column period-16 replay, not the longer preprint-level jump.

This leaves only odd d≤9, odd q≤10d for the first row's range: even q or odd p were already excluded. For these **95 reduced (p,q)**, begin with the integer corridor for every b_r, then filter pairwise candidate values with the exact left identity for source s=−2,…,10 and one full time cycle. One full pass wipes out a domain in every case (86,703 candidate values deleted overall). Hence **every reduced eventually periodic affine self-embedding schedule with 1≤p−q≤10 is impossible**, without any monotonicity assumption.

```js
const W=87867,T=2*W,M=(1n<<BigInt(W))-1n,F=x=>((x<<2n)^((x<<1n)|x))&M;let x=1n;for(let i=0;i<T;i++)x=F(x);
let y=F(x),P=1;while(y!==x&&P<64){y=F(y);P++;}if(y!==x)throw Error('cycle');
const S=[3,8,29,400],C=S.map(()=>[]);for(let t=0;t<P;t++,x=F(x))for(let j=0;j<S.length;j++)C[j].push(Number((x>>BigInt(S[j]))&1n));
const least=(w)=>w.findIndex((_,i)=>i>0&&w.every((v,j)=>v===w[(i+j)%w.length]))<0?w.length:w.findIndex((_,i)=>i>0&&w.every((v,j)=>v===w[(i+j)%w.length]));
for(const [w,g] of [[29,4],[400,8]]){const mask=(1n<<BigInt(w))-1n;let y=x;for(let i=0;i<g;i++)y=F(y);if((y&mask)!==(x&mask))throw Error('prefix period');}
console.log({W,T,P,columns:S.map((v,i)=>[v,least(C[i])])});

```

```js
const W=256,mask=(1n<<BigInt(W))-1n,states=[],seen=new Map();let x=1n;
while(!seen.has(x)){seen.set(x,states.length);states.push(x);x=((x<<2n)^((x<<1n)|x))&mask}
const a=seen.get(x),P=states.length-a;
function L(t,h){if(h<0)return 0;if(h>=W)throw Error('reach');return Number((states[a+((t-a)%P+P)%P]>>BigInt(h))&1n);}
const covered=[];
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let d=1;d<=9;d+=2)for(let q=1;q<=10*d;q+=2)if(gcd(d,q)===1){
 const p=q+d,B=Array.from({length:q},(_,r)=>{const b=[];for(let v=Math.ceil((2*q+p*(r-2))/q);v<=(r?p:0);v++)b.push(v);return b});
 function verify(r,s,v,w,j){for(let n=0;n<P;n++)if(L(q*n+r-1,s)!==L(p*n+v-1,2*v-2-p*j-w))return false;return true}
 let erased=0,passes=0;
 for(;;){let cnt=B.reduce((a,r)=>a+r.length,0);
  for(let r=0;r<q;r++)for(let s=-2;s<=10;s++){
   const l=2*r-2-s,j=Math.floor(l/q),t=l-j*q;
   const ok=(v,w)=>(r===t?v===w:(v-w)%p!==0)&&verify(r,s,v,w,j);
   B[r]=B[r].filter(v=>B[t].some(w=>ok(v,w)));
   B[t]=B[t].filter(w=>B[r].some(v=>ok(v,w)));
  }
  passes++;
  let remain=B.reduce((a,r)=>a+r.length,0);erased+=cnt-remain;
  if(B.some(b=>!b.length)||remain===cnt)break;
 }
 covered.push({p,q,erased,passes,remain:B.map(b=>b.length)});
}
console.log({a,P,cases:covered.length,erased:covered.reduce((n,x)=>n+x.erased,0),remaining:covered.filter(x=>x.remain.every(x=>x>0)).slice(0,10),passCounts:[...new Set(covered.map(x=>x.passes))]});

```

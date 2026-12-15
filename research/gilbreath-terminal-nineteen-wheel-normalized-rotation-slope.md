# Exact nineteen-wheel span slope from a normalized next-unit map

Extend the [greedy rotation proof](https://github.com/eliottcassidy2000/each-problem/blob/2f2a11e191fa7eb51fde0f890e2e324a993fd7da/gilbreath/terminal-wheel-greedy-rotation-exact-minimum-span.md). Consider a consecutive-prime band above 19 with half-gaps 1+Mt_j, M=2^k and t_j nonnegative. On W=4,849,845=3·5·7·11·13·17·19 the **sharp uniform asymptotic wheel slope** is 74923/54773, attained only at k≡6 mod 360. The next-smallest is 232/167 at k≡126. One finite certificate (not an optimized intercept) is
```
54773 sum(t_j) >= 74923 L − 333650167.
```
Use the earlier seventeen-wheel bound as well on short bands. These are statements about residue bands, not a claim that the optimizing wheel cycles are prime walks.

## Normalize once, rotate all 360 phases

Multiply residues by (2M)^−1 mod W. This preserves the units. In the resulting y coordinate, a move is y→y+b+t, with b=M^−1 mod W. Take the canonical positive integer b and the degree-one monotone lift F(y)=the least integer ≥y+b that is a unit mod W. It corresponds to the smallest available t. The function delay[z]=the distance to the next unit at or after z can be built once and reused for all phases. Then F(y)=y+b+delay[(y+b) mod W].

The ordered argument shows greedy minimizes total t for a fixed start and length. All cycles of the finite residue map have the same mean for a phase: place any two integer starts in order within one period W, then their iterates remain ordered within that same spread. Since each iteration adds b+t, the average t cannot have different limiting values. Thus visiting just one orbit per phase is sufficient. In the minimizing phase the selected cycle has 54,773 states and quotient sum 74,923; the computation replays the preceding 406 transient steps as well.

## Finite bound without enumerating all starts in each phase

For a chosen cycle, record C0, the largest cyclic partial sum of p−q t at the uniform slope p/q=74923/54773. No longer walk on that cycle can exceed C0: every full lap has nonpositive total deficit. If G is the largest gap between adjacent cycle residues in their numeric cyclic order, a start y lies at distance at most G−1 above some cycle start x after lifting by W. Monotonicity gives F^L(y)≥F^L(x), so the deficit starting at y is at most C0+q(G−1). A sliding maximum on doubled cycle prefix sums computes C0. The largest such certificate across phases, at k≡28, is C0=630327 and G=6081, giving the bound above. This certificate need not be the best possible finite intercept.

The [archived reverse-Lucas proof](https://github.com/eliottcassidy2000/abstract-structures/blob/cb665889ef48a52ff4f7cfe0b37ea9323e381e55/cards/marked-ray-escape/gilbreath-two-unit-mersenne-reverse-word.md#unconditional-exclusion-of-every-odd-two-unit-first-failure) already excludes every anchored odd first failure with exactly two units of loss, with no raw cap. This wheel is an independent necessary inequality for unanchored bands (or a band from a different route if it meets these hypotheses). It does not establish that the higher-toll mixed-parity routes produce such a band.

```js
function solve(W){
 function inv(a){let x=1,y=0,b=W;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}if(a!==1)throw Error("nonunit");return (x%W+W)%W;}
 const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
 const delay=new Uint8Array(W);let d=1;for(let i=W-1;i>=0;i--){if(gcd(i,W)===1)d=0;else d++;delay[i]=d;}
 const stamp=new Uint16Array(W),time=new Int32Array(W),sum=new Float64Array(W);
 let M=1,k=0;const data=[];
 do{const b=inv(M);let x=1,L=0,S=0;while(stamp[x]!==k+1){stamp[x]=k+1;time[x]=L;sum[x]=S;let y=x+b;if(y>=W)y-=W;const t=delay[y];S+=t;L++;x=y+t;if(x>=W)x-=W;}
 const n=L-time[x],cost=S-sum[x],g=gcd(n,cost);data.push({k,M,p:cost/g,q:n/g,cycle:n,total:cost,entry:x,walk:L});k++;M=2*M%W;
 }while(M!==1);
 return data;
}
function intercept(W,rows,p,q){
 const bad=new Uint8Array(W),delay=new Uint8Array(W);
 for(const P of [3,5,7,11,13,17,19])if(W%P===0)for(let x=0;x<W;x+=P)bad[x]=1;
 for(let i=W-1,d=1;i>=0;i--){if(!bad[i])d=0;else d++;delay[i]=d;}
 function inv(a){let x=1,y=0,b=W;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}return (x%W+W)%W;}
 let best={C:0};
 for(const {k,M,entry,cycle:n} of rows){const b=inv(M),pts=new Int32Array(n),pref=new Float64Array(2*n+1);let x=entry;
  for(let i=0;i<2*n;i++){if(i<n)pts[i]=x;let y=x+b;if(y>=W)y-=W;const t=delay[y];pref[i+1]=pref[i]+p-q*t;x=y+t;if(x>=W)x-=W;}
  if(x!==entry||pref[n]>0)throw Error("cycle or slope");
  const deck=new Int32Array(2*n+1);let head=0,end=0,def=0,j=0;for(let i=0;i<n;i++){while(head<end&&deck[head]<i)head++;for(;j<=i+n;j++){while(end>head&&pref[deck[end-1]]<=pref[j])end--;deck[end++]=j;}def=Math.max(def,pref[deck[head]]-pref[i]);}
  pts.sort();let G=pts[0]+W-pts[n-1];for(let i=1;i<n;i++)G=Math.max(G,pts[i]-pts[i-1]);const C=def+q*(G-1);if(C>best.C)best={k,def,G,C};
 }
 return best;
}
const rows=solve(4849845),rank=[...rows].sort((a,b)=>a.p*b.q-b.p*a.q).slice(0,2);
if(rows.length!==360||JSON.stringify(rank.map(x=>[x.k,x.p,x.q]))!=="[[6,74923,54773],[126,232,167]]")throw Error("slope");
const C=intercept(4849845,rows,74923,54773);
if(C.C!==333650167||C.G!==6081||C.k!==28)throw Error("certificate");
console.log(rank,C);
```

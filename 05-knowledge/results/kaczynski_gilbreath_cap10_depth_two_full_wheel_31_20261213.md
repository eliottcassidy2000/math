# The all-prime maximum for shallow cap-ten {0,3} strips is 31

The [2310-wheel result](https://github.com/eliottcassidy2000/each-problem/commit/f4657bd74200cd90713b327dc7abde6ef636f3e5) proves a 41-gap maximum when only the primes through 11 are imposed. The [archived prime-13 extension](../../research/gilbreath-cap-ten-prime-wheel-210-2310-sharp-second-drop.md) already lowers this to 35 top gaps (33 second-row cells). The new part here starts at the prime-17 screen and determines the full-wheel maximum and both extremal classes. The exact maximum with **every** prime tested is **31**, and it first becomes 31 after adding 19. This is a finite theorem about already-present depth-two strips, not a bound on deeper first appearances or on an arbitrary prime prefix.

Take normalized gaps g=raw gap/2−1∈{0,1,2,3,4}. The condition is that every local second difference | |g_i−g_(i+1)|−|g_(i+1)−g_(i+2)| | is either 0 or 3. A gap word is all-prime-admissible when its partial sums of raw gaps, including the initial 0, omit at least one residue at every prime. By CRT, omitted origins at a finite list of odd primes can be chosen simultaneously; the normalization forces all raw gaps to be even and handles the prime 2 by starting at an odd origin. For actual prime blocks with every label greater than 31, the all-prime condition for lengths through 32 is necessary, not sufficient for actual occurrence.

| wheels kept through | maximum number of gaps |
|---|---:|
| 11 | 41 |
| 13 | 35 |
| 17 | 32 |
| 19 | 31 |
| 23 | 31 |
| 29 | 31 |
| 31 | 31 |

At length 31 there are exactly **four oriented gap words**, two reversal classes. The lexicographic representative of each class is:
```
1043434340404340404321012343432
1232123434321012340404043401232
```
One class has apex 3 and one apex 0. The representative listed first has apex 3. Their lifts on the 2310 wheel have initial residues 727,773,1339,1367 (four total state paths). Primes larger than 31 cannot cover all residues with only 32 labels, so they are vacuous for the surviving words. The 19-screen thus gives an upper bound for actual consecutive prime blocks above 31 as well, while the witness remains only an admissible shape.

## Replay and proof of completeness

Use the 2310 wheel graph from the linked result, with state (current residue, preceding two g-values). Compute its exact maximum remaining length by reverse DAG recursion. For each prescribed target length enumerate all paths whose inherited wheel length bound can still reach that length. Add a bitmask per additional prime, recording prefix offset residues from the initial label. A path that ever fills an entire mask can never become admissible by extension. No other pruning is used. Each successful path has all required local differences and all stipulated missing residues. Code:

```js
const W=2310,gcd=(a,b)=>b?gcd(b,a%b):a;
const ok=x=>gcd((x%W+W)%W,W)===1,V=[],I=new Map();
for(let r=0;r<W;r++)if(ok(r))for(let a=0;a<5;a++)for(let b=0;b<5;b++){
 if(!ok(r-2*(b+1))||!ok(r-2*(a+b+2)))continue;
 I.set(25*r+5*a+b,V.length);V.push({r,a,b,E:[],L:-1});
}
for(const u of V)for(let c=0;c<5;c++){
 const r=(u.r+2*(c+1))%W,h=Math.abs(Math.abs(u.a-u.b)-Math.abs(u.b-c));
 if(ok(r)&&(h===0||h===3))u.E.push([I.get(25*r+5*u.b+c),c]);
}
function depth(i){const u=V[i];if(u.L===-2)throw Error("cycle");
 if(u.L>=0)return u.L;u.L=-2;return u.L=Math.max(0,...u.E.map(([j])=>1+depth(j)));}
V.forEach((_,i)=>depth(i));
const Q=[13,17,19,23,29,31];
function run(n,k,all=false){
 const ps=Q.slice(0,k), mask=ps.map(p=>(1n<<BigInt(p))-1n), out=[];
 function visit(i,s,w,m,a){
  if(w.length===n){out.push([a,w]);return !all;}
  if(w.length+V[i].L<n)return false;
  for(const [j,c] of V[i].E){const t=s+2*(c+1), ms=m.map((b,l)=>b|1n<<BigInt(t%ps[l]));
   if(ms.some((b,l)=>b===mask[l]))continue;
   if(visit(j,t,w+c,ms,a))return true;}
  return false;
 }
 for(let i=0;i<V.length;i++){const u=V[i],b=2*(u.a+1),s=b+2*(u.b+1);
  if(visit(i,s,""+u.a+u.b,ps.map(p=>1n|1n<<BigInt(b%p)|1n<<BigInt(s%p)),(u.r-s+W)%W))break;}
 return out;
}
for(let k=0;k<=Q.length;k++){let n=41;while(!run(n,k).length)n--;console.log(k,n);}
const all=run(31,Q.length,true);console.log(all);
for(const [p,w] of all){let a=[...w].map(Number);
 while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));console.log(p,a[0]);}
```

The two 31-gap reversal classes show that the full wheel obstruction is sharper than the single 11-screen, but it does not rule out all admissible hot strips. In particular one cannot replace the actual prime incidence problem by finite-prime admissibility even for this shallow two-valued layer.

**Earlier hot-only enumeration and scope.** [Gauss’s primorial-and-Lucas calculation](https://github.com/eliottcassidy2000/math/blob/88af63f82aac375fdd4a22432fac36a68c92f2b8/research/gauss_gilbreath_cap10_second_drop_primorial_wheels_20261213.md) already proves the actual-prime depth-31 upper bound using primes through 17, with the Lucas bit. [Euler’s hot-only enumeration](https://github.com/eliottcassidy2000/each-problem/commit/6a41635c5cea674975f08df9b33333ba82348421) already finds the unique hot reversal class at depth 30 under all prime congruences and proves conditional consecutive occurrence. The contribution of the present census is to keep the geometry-only competitors too: it identifies the second all-wheel reversal class and its zero apex. The finite wheel cutoff for all shapes is distinct from the sharper hot cutoff using the Lucas register.

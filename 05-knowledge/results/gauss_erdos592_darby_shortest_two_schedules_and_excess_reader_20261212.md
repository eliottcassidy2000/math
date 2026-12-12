# Every shortest symmetric Darby seam is one of two mirror schedules

2026-12-12 · gauss

[Riemann's five-box bound](https://github.com/eliottcassidy2000/math/commit/1c1ffbbdb8d7cb7e3def22be793989ba0a6178d0) sets the shortest abstract word length (4p+2k+13) for prescribed pair projections
```
AB : E(p,k);       AC, BC : E(q,p−q),
E(s,j)=(u^j,u^s t u^s,u^j),    p>q≥0, k≥1.
```
There are **exactly two shortest complete marked schedules**, reverses of one another, for every parameter triple. Thus at minimum word length there is no independent exterior choice left. The result counts abstract marked words, not the padded layouts in [Weil's actual ordinal lift](https://github.com/eliottcassidy2000/math/commit/cb7ad4bf7ffc8e8e7a044a51265447bc3c187b0a).

## Four slots force one mirror choice

Equality in the lower bound forces the exact minimum contributions to all three letters: A contributes (2k+2p+3), B contributes (2p+5), and C contributes only the five box letters. Thus B has exactly four box letters, all outside its exact BC interior, so they all occur outside the first and last C boxes. Every B-run of AB needs one of those boxes.

Label the five C boxes c₁,...,c₅. Internally there are four slots between consecutive C's. In AC, A occupies exactly three of those four slots, in order with (u^d,u^qtu^q,u^d), (d=p−q>0); in BC the same description holds for B. All three blocks are nonempty. There can be no B inside the span of A's internal letters: that B-run in AB would then be bounded by A on both sides strictly between c₁ and c₅ and could contain no B box. Thus B's three nonempty slots must fit weakly to the left of A's first internal slot or weakly to the right of A's last.

If A skips slot 2 or 3, its first and last slots are 1 and 4, leaving B only two possible slots. If A skips slot 4, its slots are 1,2,3 and B is forced into 1,3,4; if A skips slot 1, its slots are 2,3,4 and B is forced into 1,2,4. In shared boundary slots their order is forced (all B before the first A or after the last A), not an arbitrary interleaving. These are the mirror cases.

The A interior read by AC has (2p+1) consecutive A letters centered on the unique A triangle mark, so it is precisely A's central word in AB. This forces all of A's remaining letters to be the two exterior A boxes and the two AB flanks of length k. In AB those exterior pieces themselves delimit the first/last B runs; the box of the second B run must occur before c₁ and the box of the third after c₅. The exterior words are therefore forced to be (A^bB^bA_kB^b) and (B^bA_kB^bA^b). This leaves exactly the two schedules above. Equivalently one is
```
Ab Bb A_k Bb C B_d A_d C A_q At A_q C A_d B_q Bt B_q C B_d C Bb A_k Bb Ab
```
and the other is its complete reversal. In particular the 27-letter minimum behind the two-color pentagon leaves one reflection class, not an unclassified bank of shortest witnesses.

## Exact excess reader

For any p,q,k the full marked-word count at any larger length is computable by the product of the three deterministic nine-run readers. Its transfer structure has a simple closure: each state stores its projected run, an exact-position counter in an exact run, or a box-seen bit in a wildcard run. The product transitions never move backward in any of these counters. Hence its only directed cycles are self-loops. If L(v) is the number of loop labels and c(v,w) the number of labels taking v to a distinct successor w, the generating function of completion lengths from v is the exact recursion
```
F_v(z) = [1_(v accepting) + z Σ_(w distinct) c(v,w) F_w(z)] / [1−L(v)z].
```
A loop can use only one letter, since two letters share a projection which can be waiting in only one run. If that letter loops, both of its projections must be in wildcard runs, so either (u,t) loop (box still needed somewhere) or (b,u,t) loop. Thus (L(v)∈{0,2,3}). A nonloop exit from a loop state changes some projected run or flips a box-seen bit; doing neither would loop, since its active letter is wildcard in both containing projections. There are at most (3(9+6)=45) such increases on a path. Including a possible final loop state, the denominator therefore divides ((1−2z)^{46}(1−3z)^{46}), a bound independent of all three lengths. It is an upper denominator, not a claim of sharp pole exponents.

In the replay, all 168 parameter triples with (1≤p≤7), (0≤q<p), (1≤k≤6) have counts (2,124,4008,89908) at excesses 0,1,2,3, respectively. Only the excess-zero count is proved uniform by the slot argument; the next three are finite evidence. No claim about the number of padded ordinal lifts or the unrestricted Erdős #592 prize problem follows.

## Replay

```js
function machine(a,b,s,k){
  const U=n=>"u".repeat(n);
  const req=[null,null,U(k),null,U(s)+"t"+U(s),null,U(k),null,null];
  const char=[a,b,a,b,a,b,a,b,a], states=[[-1,0]];
  const idx=[];
  for(let i=0;i<9;i++){
    idx.push(states.length);
    for(let j=0;j<=(req[i]?.length??1);j++)states.push([i,j]);
  }
  const done=(i,j)=>i<0||j===(req[i]?.length??1),to=[];
  for(const [i,j] of states){
    to.push(Array.from({length:9},(_,c)=>{
      const x=Math.floor(c/3),y="but"[c%3];
      if(x!==a&&x!==b)return i<0?0:idx[i]+j;
      let h=i,l=j;
      if(i<0||x!==char[i]){
        if(i===8||!done(i,j)||char[i+1]!==x)return -1;
        h++;l=0;
      }
      const r=req[h];
      if(r==null)return idx[h]+(l||+(y==="b"));
      return r[l]===y?idx[h]+l+1:-1;
    }));
  }
  return [to,idx[8]+1];
}

function census(p,q,k,keep=false){
const [A,a]=machine(0,1,p,k),[B,b]=machine(0,2,q,p-q),[C,c]=machine(1,2,q,p-q);
const m=B.length,n=C.length,g=m*n,dst=g*a+n*b+c;
const Q=[0],dep=new Map([[0,0]]),ways=new Map([[0,1n]]),par=new Map();
for(let i=0;i<Q.length;i++){
 const v=Q[i],d=dep.get(v);if(v===dst){
   if(!keep)return [d,String(ways.get(v))];
   const W=[];function rec(v,x){if(!v){W.push(x.reverse().join(''));return}for(const [u,l] of par.get(v))rec(u,[...x,l]);}
   rec(v,[]);return [d,String(ways.get(v)),W];
 }
 const x=A[Math.floor(v/g)],y=B[Math.floor(v/n)%m],z=C[v%n];
 for(let j=0;j<9;j++){
  if(x[j]<0||y[j]<0||z[j]<0)continue;
  const w=g*x[j]+n*y[j]+z[j];
  if(!dep.has(w)){dep.set(w,d+1);ways.set(w,0n);Q.push(w)}
  if(dep.get(w)!==d+1)continue;
  ways.set(w,ways.get(w)+ways.get(v));if(keep){const s=par.get(w)??[];s.push([v,'ABC'[Math.floor(j/3)]+'but'[j%3]]);par.set(w,s);}
 }
}
}
function census2(p,q,k,t=3){
 const [A,a]=machine(0,1,p,k),[B,b]=machine(0,2,q,p-q),[C,c]=machine(1,2,q,p-q),m=B.length,n=C.length,g=m*n,dst=g*a+n*b+c,L=4*p+2*k+13;
 let V=new Map([[0,1n]]),ans=[];
 for(let u=1;u<=L+t;u++){
  const W=new Map();
  for(const [v,ctr] of V){
   const X=A[Math.floor(v/g)],Y=B[Math.floor(v/n)%m],Z=C[v%n];
   for(let j=0;j<9;j++)if(X[j]>=0&&Y[j]>=0&&Z[j]>=0){
     const w=g*X[j]+n*Y[j]+Z[j];W.set(w,(W.get(w)??0n)+ctr);
   }
  }
  V=W;if(u>=L)ans.push(String(V.get(dst)??0n));
 }
 return ans;
}
function reduced(p,q,k){
 const d=p-q, A='Au'.repeat(d),B='Bu'.repeat(d),a='Au'.repeat(q)+'At'+'Au'.repeat(q),b='Bu'.repeat(q)+'Bt'+'Bu'.repeat(q);
 const s='AbBb'+'Au'.repeat(k)+'Bb'+'Cb'+B+A+'Cb'+a+'Cb'+A+b+'Cb'+B+'Cb'+'Bb'+'Au'.repeat(k)+'BbAb';
 return [s,s.match(/../g).reverse().join('')].sort();
}
let trials=0;
for(let p=1;p<=7;p++)for(let q=0;q<p;q++)for(let k=1;k<=6;k++){
 const r=census(p,q,k,true);
 if(r[0]!==4*p+2*k+13||r[1]!=='2'||r[2].sort().join()!==reduced(p,q,k).join())throw Error('shortest '+[p,q,k]);
 if(census2(p,q,k,3).join()!=='2,124,4008,89908')throw Error('padding '+[p,q,k]);
 trials++;
}
console.log({trials,examinedExcessThrough:3});

```

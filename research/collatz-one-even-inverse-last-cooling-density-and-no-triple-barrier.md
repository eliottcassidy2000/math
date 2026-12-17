# One even inverse unlocks cooling but not the depth-64 triple-free remainder

A single even inverse between two odd runs is an exact, inexpensive test of a genuine smaller pre-drop join. It **raises the final-even-landing density from 42.7012% to 45.9167%** among initial all-odd run lengths. In contrast, for the **44,719** remaining depth-64 triple-free words from the [four-rewrite census](https://github.com/eliottcassidy2000/math/blob/31f0c7a1e622ac0aad8ee7dc57ea827eebe99984/research/collatz-no-111-depth-64-four-local-joins-and-root-residue-barrier.md), no inverse word of this shape at a later even-incoming landing gives a new eventual smaller-source certificate, at **any** reverse length. These are different forward families.

## Final even landing after an initial odd run

As in the [pure-odd phase test](https://github.com/eliottcassidy2000/math/blob/491e622d6e1fe4600bd6c357d8b10e45f508f057/research/collatz-even-cooling-all-odd-fresh-arms.md), put α=log₄(3/2), b=floor(kα), θ=kα−b. Use n=2^k m−1 with enough subsequent even shortcuts. On sufficiently large lifts at each fixed k, the final pre-drop even-numbered cooling index is 2b and its height is y=(3^k m−1)/4^b. In the coordinate X=y+1, an odd inverse is X↦2X/3 and an even inverse is X↦2X−1.

After j odd inverses and one even inverse, a further odd inverse is possible only if j is **exactly** v₃(y+1): leaving any power of 3 before the even inverse makes its output −1 mod 3. Here j=1+v₃(b) by LTE, for the nonzero cooling indices under study. For J total odd inverses with J>j, the exact test, independent of the lift whenever J≤k, is
```
(2^(j+1)−3^j)4^b ≡ 2^(j+1)  (mod 3^J).
```
Indeed the final shifted height is (2/3)^(J−j)(2(2/3)^j(y+1)−1). Integrality of the expression forces all the intermediate odd inverses and the even inverse on the same height. This is an odd-first reverse arm, whereas the occupied incoming step is even, making the final forward edge of the rival fresh. The smaller-source test on large lifts is strict negative relative multiplier, namely J>(θ+1/2)/α. If that shortest possible J fails the congruence, longer odd continuations do not rescue it.

On the complement of the pure-odd certificate, θ≥jα, so j can only be 1,2,3 and the needed J is at most 6. For each fixed such j and admissible θ, exactly one b mod 3^(J−1) solves the congruence: 4 generates the principal units modulo 3^J, and the right-hand side after division by 2^(j+1)−3^j differs from 1 by exact valuation j. That class automatically enforces v₃(b)=j−1, so the three j contributions are disjoint. Integrating uniform (b mod 3^(J−1), θ) from irrational rotation gives the additional density
```
(2α−1/2)/9 + (3α−1/2)/27 + (4α−1/2)/81 + (9/2−15α)/243
  = (26α−5)/81.
```
Adding 4α/3+1/27 from pure odd arms gives **(134α−2)/81 = 0.459166512942…**. The density is in run length k, not in seeds. For example, 95 and the smaller 71 meet at 182 after 7 and 5 shortcuts, and 63 and the smaller 47 meet at 182 after 8 and 6 shortcuts. In both cases the marked starting orbit has not yet dropped. This complements [the exact cancellation at the second cooling index](https://github.com/eliottcassidy2000/math/blob/92c53e8f33a6647cce10ebfebfa6343151666d2f/research/collatz-second-cooling-exact-fresh-inverse-length.md); the final even index varies with k, so its offset usually must be retained.

## Why the same word type gives nothing further in the triple-free bank

On a depth-64 parity cylinder write the i-th landing height as y=(3^t x+C)/2^i, with t earlier odd steps. Test only marked incoming-even edges so that the reverse starts odd and is fresh. For an inverse word with j≥1 odds, one even, then J−j≥1 odds, the exact marked congruence is
```
2^(j+1)·3^t x ≡ 3^j·2^i − 2^(j+1)(C+2^i)  (mod 3^J).
```
If v₃(C+2^i)<t, it forces that value of j for all lifts (or fails if zero). Otherwise all candidates have j≥t; choosing j=t and J=t+3 would already give a nonempty conditional class and strict smaller slope, for t≥1. Indeed the right side is then divisible by 3^t, and 2^(t+4−i)≤16<27. In the forced-j<t case, the first strictly smaller slope is also achieved by J=t+3 at latest, and a longer continuation cannot fix failed integrality at the first eligible J. The only equal-slope opportunity would have i=t+1 and J=t, hence one even step in the entire forward prefix. Avoiding 111 and ending in that even step forces t≤2; the only t≥2 case is 110, whose landing has no odd inverse. Thus the finite test below, extending past t+3, rules out the entire word shape as an eventual certificate in this bank, not just a length cutoff. It does not test finite carry-only exceptions for a strictly larger slope.

The four known local checks remove exactly 29,411 words. Across the 44,719 remaining words, the replay checks 99,019 distinct even-incoming prefixes and finds no additional whole or conditional cylinder of this shape. The [length-10 phase repair](https://github.com/eliottcassidy2000/math/blob/2161eb3628c1f35287fdb4dbe70795bc8f0cc5f1/research/collatz-no-111-first-new-later-ternary-phase-length-ten.md) is not contradicted: its named example lands at the first **odd** shortcut, which needs an even-first reverse word. This distinguishes a revealed phase from a forced odd-chain unlock, consistent with the [same-address atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md).

## Replay

```js
const P2=Array.from({length:80},(_,i)=>2n**BigInt(i)),P3=Array.from({length:80},(_,i)=>3n**BigInt(i));
const mod3=x=>Number((x%3n+3n)%3n);
function fwd(H){const out=[];function go(j,r,u,t,run){
 if(j===H){out.push(r);return;}
 for(let e=0;e<2;e++){const s=t+e;if(e&&run===2||P3[s]<P2[j+1])continue;
 const f=Number(u&1n)!==e,a=u+(f?P3[t]:0n);
 go(j+1,r+(f?P2[j]:0n),e?(3n*a+1n)/2n:a/2n,s,e?run+1:0);
 }}go(0,0n,0n,0,0);return out;}
const mod=(x,m)=>(x%m+m)%m;
function inv(x,m){let a=0n,b=1n,u=m,v=x%m;while(v){let q=u/v;[u,v]=[v,u-q*v];[a,b]=[b,a-q*b];}return mod(a,m);}
function run(H,R){
 const inv2=Array.from({length:R+2},(_,i)=>Array.from({length:R+1},(_,j)=>j?inv(P2[i],P3[j]):0n));
 const words=fwd(H),M=P2[H],cache=new Map(),oldcl={n:0};const hist=Array(R+1).fill(0),hp=Array(R+1).fill(0),ex={},split={};
 for(const r of words){
  let y=r,B=M,w=0,word="",t=0,C=0n,old=false,ks=[];
  for(let i=0;i<=H;i++){
   if(i>=3&&((w&7)===4||(w&31)===16)&&2n*B<3n*M)old=true;
   if(i>=7&&(w===204||(w&127)===76)&&16n*B<27n*M)old=true;
   if(i>0&&!(w&1))ks.push([i,t,C,word]);
   if(i===H)break;
   const b=Number(y&1n);w=(w*2+b)&255;word+=b;
   if(b){C=3n*C+P2[i];t++;B=3n*B/2n;y=(3n*y+1n)/2n;}
   else{B/=2n;y/=2n;}
  }
  if(old){oldcl.n++;continue;}
  let best=null,part=null;
  for(const [i,t,C,word] of ks){
   if(!cache.has(word)){
    const W=C+P2[i];let j0=0,v=W,a=null,b=null;
    while(j0<t&&v%3n===0n){j0++;v/=3n;}
    for(let j=Math.max(1,j0);j<=R-2;j++){
      if(j0<t&&j!==j0)break;
      let s=j+1;while(s<R&&P2[s+1]*P3[t]>=P2[i]*P3[s])s++;
      if(s>=R)continue;
      const D=P3[j]*P2[i]-P2[j+1]*W,d=Math.max(0,s-t);
      if(D%P3[Math.min(s,t)]!==0n)continue;
      const c=d?mod(D/P3[t]*inv2[j+1][d],P3[d]):0n;
      const cert={i,j,l:s-j,len:s+1,d,c:c.toString(),word};
      if(!d&&(!a||cert.len<a.len))a=cert;
      if(d&&(!b||cert.len<b.len))b=cert;
    }
    cache.set(word,[a,b]);
   }
   const [a,b]=cache.get(word);if(a&&(!best||a.len<best.len))best=a;
   if(b&&(!part||b.len<part.len))part=b;
  }
  if(best){hist[best.len]++;ex[best.len]??={...best,r:r.toString()};}
  if(part){hp[part.len]++;split[part.len]??={...part,r:r.toString()};}
 }
 return {H,R,words:words.length,old:oldcl.n,cache:cache.size,hist,hp,ex,split};
}
const result=run(64,64);
if(result.words!==74130||result.old!==29411||result.cache!==99019||result.hist.some(Boolean)||result.hp.some(Boolean))throw Error('census');
console.log({words:result.words,removed:result.old,prefixes:result.cache,whole:result.hist.reduce((a,b)=>a+b),partial:result.hp.reduce((a,b)=>a+b)});const Q=(b,k)=>b**BigInt(k),v3=x=>{let t=0;while(x%3n===0n){t++;x/=3n;}return t;};
function odd(x){const u=2n*x-1n;return u%3n||u<3n?null:u/3n;}
for(let k=8;k<=192;k++){
  const A=Q(3n,k);let b=0;while(Q(2n,k+2*b+2)<A)b++;const r=2*b,j=1+v3(BigInt(b)),F=Q(2n,k+r);
  let S=j+1;while(Q(2n,S+1)*A>=F*Q(3n,S))S++;
  const pure=Q(2n,j)*A<F*Q(3n,j);
  const mixed=mod((Q(2n,j+1)-Q(3n,j))*Q(4n,b)-Q(2n,j+1),Q(3n,S))===0n;
  const D=Q(2n,r+2),m=inv(A,D)+D*Q(2n,4*k);
  const n=Q(2n,k)*m-1n,y=(A*m-1n)/Q(2n,r);
  let x=y,z=odd(x),seen=false,count=0;
  while(z!==null){x=z;count++;if(x<n)seen=true;z=odd(x);}
  if(count!==j||seen!==pure)throw Error("pure "+k);
  if(!pure){x*=2n;z=odd(x);let seen=false;while(z!==null){x=z;if(x<n)seen=true;z=odd(x);}
  if(seen!==mixed)throw Error("mixed "+k);}
}
const T=n=>n&1n?(3n*n+1n)/2n:n/2n;
for(const [n,x,k,j] of [[95n,71n,7,5],[63n,47n,8,6]]){
 let a=n,b=x;for(let i=0;i<k;i++){a=T(a);if(a<n)throw Error("drop");}for(let i=0;i<j;i++)b=T(b);
 if(a!==182n||a!==b)throw Error("fixture");}

```

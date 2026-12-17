# The shared-start slot-9 bit has a second clock: 21

For the width-13 pinned four-gram model with **shared wheel starts**, the possible eventual periods of a universal binary ninth-half-gap sensor are exactly the multiples of **15 or 21**. At period 21 the three exceptional values **4, 12, 16** are forced and sufficient. For [separate wheel starts](https://github.com/eliottcassidy2000/math/blob/2a39d9ac2209185acf5efe9e1b11888e7c52df93/research/gilbreath-gap-nine-one-universal-bit-two-exceptions.md), every working eventual period is divisible by 15. A common start therefore licenses replacing prime 5 by prime 7 in the readout, but not dropping both.

### Period 21 works

Report 1 at x≡2 mod 3, or at x≡1 mod 3 with x mod 7 in {1,3,4,6}. Override actual 4 to 0 and actual 12 and 16 to 1. In the linked [36-template replay](https://github.com/eliottcassidy2000/math/blob/a718387ce103ab3438f9fa99abaab6d003eb49ab/research/gilbreath-fourgram-one-record-chosen-comparison-and-fixed-three.md), enforce the shared residue wheel modulo 3, 5, 7. This intersects availability of the phase in the union of the two tapes, not the availability of a possibly different phase for each tape. There is one fixed ninth-gap value in each pair. For the free value it suffices to check 1–121: 1–16 includes every anchor and exception, while 17–121 spans a full period of the combined mod-105 tests. The only residual collision is {8,12}, excluded by the [exact final-fold inverse](https://github.com/eliottcassidy2000/math/blob/2f8b82a27ec2ac59ea9e8fee76c5644b97f3e9bd/research/ramanujan-gilbreath-gap-nine-one-nonmonotone-bit.md). The diagnostic uses mod 21, but the *admissibility model* still uses prime 5. Multiples of 21 or 15 are periods of the corresponding established tails.

### No other eventual periods

Let L be the product of odd primes through 23. A common-wheel swap family with fixed ninth gap a and variable ninth gap x can force the opposite of a's bit on an entire progression modulo L, for sufficiently large x. Choose each residue of x by CRT, and choose a legal common start at each prime. Larger primes have more residues than the at most 28 sites, and prime 2 is automatic. The replay checks the deck symbolically and verifies that the opposite first-failure depths hold on the entire real ray x≥L, by affine sign propagation.

If two such progressions agree modulo gcd(m,L), an eventually m-periodic bit must color both anchors alike: arbitrarily large points in both progressions inherit the same m-residue. Use these two contradictions to the literal edge 4↔10:

- **If 3 does not divide m**, join anchors 4 and 8 by progressions agreeing at 5 with residue 2, at 7 with residue 6, and with residue 0 at every larger prime through 23. Join anchors 8 and 10 using residue 4 at 5 and 2 at 7, again 0 above 7. Their residues at 3 may differ. This forces all three anchors to agree.
- **If neither 5 nor 7 divides m**, join anchors 4 and 10 by progressions agreeing at 3 with residue 1 and at all primes above 7 with residue 0. Only residues at 5 and 7 differ.

At period 21, pump the common-wheel edges 4↔67 and 16↔121 by multiples of L. The large endpoints stay in their respective anchors' own classes mod 21, forcing exceptions at 4 and 16. The literal path 8↔6↔12 forces actual 8 and 12 to agree, but the pumped 8↔75 edge forces the opposite color at arbitrarily large values congruent to 12. Thus 12 is also necessary.

This is a wheel-admissible tape result, not a consecutive-prime realization or a proof of Gilbreath.


### The minimum period with one exception

The least shared-start period permitting a single exception is **105**: report 1 on residues 1,3,4,8 mod 15 and on residue 12 mod 105, except report 0 at actual 16. Substitute `x=>x!==16&&(x%105===12||[1,3,4,8].includes(x%15))` for bit in the same replay.

If a working period m<105 is divisible by 15, then gcd(m,L)=15, so the pumped 8↔27 and 16↔61 edges still force both 12 and 16 to be exceptions. If 21 divides m, gcd(m,L)=21 and all three lower bounds still apply. Zero exceptions are impossible at any period by the [16↔x all-moduli family](https://github.com/eliottcassidy2000/math/blob/70c37dbcafbe677a47eeea0730cc4de4464c2744/research/gilbreath-fourgram-gap-nine-no-periodic-read.md). The period/exception Pareto frontier is therefore (15,2) and (105,1).

### Replay

Append to the linked generator with `keep` and `ex`.

```js
const P=[3,5,7,11,13,17,19,23],L=P.reduce((a,b)=>a*b,1);
const bit=x=>x!==4&&(x===12||x===16||x%3===2||x%3===1&&[1,3,4,6].includes(x%7));
function mask21(w,v,p){let z=0,m=1;for(const i of w){z=(z+v[i])%p;m|=1<<z;}return m;}
function allows21(a,b,V,p,k,x){
 const v=V.map(y=>y==null?null:y%p);if(k>=0)v[k]=x%p;
 function go(i){if(i===v.length)return (mask21(a,v,p)|mask21(b,v,p))!==((1<<p)-1);
  if(v[i]!=null)return go(i+1);
  for(let r=0;r<p;r++){v[i]=r;if(go(i+1)){v[i]=null;return true;}}v[i]=null;return false;}
 return go(0);
}
function dep21(w){let n=0;while(w.length&&w[0]===1){n++;w=w.slice(1).map((v,i)=>Math.abs(v-w[i]));}return n;}
for(const [a,b,V] of keep.values()){
 const A=a[8],B=b[8],k=V[A]==null?A:V[B]==null?B:-1;
 if(k>=0&&V[A]==null&&V[B]==null)throw Error('no anchor');
 for(const x of k<0?[0]:Array.from({length:121},(_,i)=>i+1)){
  if(k>=0&&V.includes(x))continue;
  const W=V.slice();if(k>=0)W[k]=x;
  if(bit(W[A])===bit(W[B])&&[3,5,7].every(p=>allows21(a,b,V,p,k,x))){
   if([W[A],W[B]].sort((x,y)=>x-y).join()!=='8,12')throw Error('unexpected collision '+[W[A],W[B]]);
   const u=a.slice(0,12).map(i=>W[i]),v=b.slice(0,12).map(i=>W[i]);
   if(dep21(u)!==dep21(v)||dep21(u)===12&&ex(u).sort((x,y)=>x-y).join()!==ex(v).sort((x,y)=>x-y).join())throw Error('tail');
  }
 }
}
const starts=[[4,[1,2,4,8,16,2,4,8,0,8,16,2,4],[1,2,4,8,0,8,16,2,4,8,16,2,4]],[8,[1,2,4,8,10,8,10,8,0,10,8,10,2],[1,2,4,8,10,8,0,10,8,10,8,10,2]],[8,[1,2,4,8,10,8,10,8,0,10,8,10,8],[1,2,4,8,10,8,0,10,8,10,8,10,8]],[10,[1,2,4,8,10,8,10,8,0,8,10,8,1],[1,2,4,8,10,8,0,8,10,8,10,8,1]]];
const residues=[[1,2,6,0,0,0,0,0],[0,2,6,0,0,0,0,0],[0,4,2,0,0,0,0,0],[1,4,2,0,0,0,0,0]];
const deck21=w=>JSON.stringify([w.slice(0,4),w.slice(-4),w.slice(3).map((_,i)=>w.slice(i,i+4).join()).sort()]);
function ad21(a,b,p,x,phase=0){
 const m=w=>{let z=0,h=1;for(const y of w){z=(z+(y===x?phase:y))%p;h|=1<<z;}return h;};
 return (m(a)|m(b))!==((1<<p)-1);
}
function af21(w,b){let v=w.map(y=>[y===b?L:0,y]),n=0;
 while(v.length){const [a,c]=v[0];if(a!==0){if((a+c-1)*a<=0)throw Error('wall sign');return n;}
  if(c!==1)return n;n++;v=v.slice(1).map(([u,z],j)=>{const s=u-v[j][0],p=z-v[j][1];
   const h=Math.sign(s+p)||Math.sign(s);if(h*s<0)throw Error('fold sign');return [h*s,h*p];});}return n;}
for(const [i,[q,a,b]] of starts.entries()){
 if(a[8]!==0||b[8]!==q||deck21(a)!==deck21(b)||P.some((p,j)=>!ad21(a,b,p,0,residues[i][j])))throw Error('CRT row');
 if(af21(a,0)===af21(b,0))throw Error('not an infinite pair');
}
const exceptions=[["4,67",[1,2,4,8,16,2,4,8,67,8,16,2,4],[1,2,4,8,67,8,16,2,4,8,16,2,4]],["16,121",[1,2,4,8,16,2,4,8,121,2,4,8,16],[1,2,4,8,121,2,4,8,16,2,4,8,16]],["8,75",[1,2,4,8,16,2,4,8,75,16,2,4,8],[1,2,4,8,75,16,2,4,8,16,2,4,8]],["6,8",[1,2,4,8,6,6,6,85,8,6,6,85,2],[1,2,4,8,6,6,85,8,6,6,6,85,2]],["6,12",[1,2,4,8,6,12,12,12,6,12,12,6,40],[1,2,4,8,6,12,12,6,12,12,12,6,40]],["4,10",[1,2,4,8,10,8,10,23,4,8,10,23,1],[1,2,4,8,10,23,4,8,10,8,10,23,1]]];
for(const [i,[k,a,b]] of exceptions.entries()){
 const [x,y]=k.split(',').map(Number);
 if([a[8],b[8]].sort((a,b)=>a-b).join()!==k||deck21(a)!==deck21(b)||P.some(p=>!ad21(a,b,p,-1))||dep21(a)===dep21(b))throw Error('literal edge');
 if(i<3&&(af21(a,y)===af21(b,y)||y%21!==[4,16,12][i]))throw Error('exception ray');
}
```

# Rule30 fixed cleanup C: two exact bad orbits through depth 384 and a guaranteed 23-state tail compiler

The [depth384 repair](https://github.com/eliottcassidy2000/math/blob/08a41d361d87b0dccb8f05f9c956c9cd06008cc5/research/hardy-rule30-depth384-phase-wait-repair-fixed-cleanup.md) demonstrates that literal repetitions can fail and small zero waits restore them. Here is an exhaustive census of the **entire** recurrent bank for the familiar 56-bit desired-output pulse

    C=11111011111101110111011011111001100000111111000111000111

not only its actual post-Y residuals. The census includes the basin of the reject mark, not just equality at the pulse endpoint. It gives a constructive guarantee for arbitrary small residual banks, without a beam search.

## Exact two-state bad basin

In K-layer stack notation let m=3 at the highest digit, zero elsewhere. For a state s define tail width by the position of its least nonzero quaternary digit. The zero-input basin of m is exactly the states of tail width 1: G0 has unique zero preimage, so the first nonzero position is invariant under zero input, and a nonzero deepest digit becomes 3 within two zero steps.

Let D_K be the set of ordinary recurrent starting states whose endpoint after the compiled C_K lies in this basin. The exact D_K for all K<=384 is:

* K<29: empty;
* 29<=K<38: one state, padded from tail width 29, low/high binary planes hexadecimal (14b4b56b,14545555);
* 38<=K<=384: that state and one from tail width 38, low/high planes (3a54eb14eb,29ccaaf355).

At their birth depths 29 and 38 each witness belongs to an exact 24-cycle under T0 and lands literally at m after C. They are in different cycles (their first nonzero layers differ, invariant under zero time). At K=384 the full 43,826-state recurrent bank is replayed through the compiled pulse. Its only ordinary basin endpoints are those two states; both actually equal m. All other cycles, including 801 orbits of period48, are disjoint from the bad basin. The two bad orbits each have exactly ONE bad named phase, not an entire bad cycle.

This largest-depth audit suffices for all smaller K: embedding a state by inserting a new zero lower digit transports a compiled C_K input to the old K digits followed by precisely two zero outputs. Indeed the causal inverse F(w)_t=w_t xor(w_(t−1) OR w_(t−2)) is exactly the raw word for the next lower layer, with the extra zero tail. The zero digit initialized at zero emits the old word and two zeros, so embedding preserves the reject basin of the old endpoint. Thus any additional bad state at an earlier depth would embed to an additional one at depth384. Conversely the two named birth witnesses are directly replayed and embed forward. This proves the all-depth-within-range claim without trusting a sample of intermediate sizes.

## Exact common wait test and a guaranteed small residual compiler

For any recurrent ordinary support A, a candidate in the 29-orbit or 38-orbit forbids exactly one residue of the zero wait modulo24. No candidate from any other orbit forbids anything. The safe classes are therefore exactly the complement of a union of at most |A∩(orbit29 union orbit38)| singleton classes, regardless of the largest clock period in A. In particular if this intersection has <=23 elements (and hence if |A|<=23), some wait in 0..23 is safe.

A separate first-mismatch shrinking theorem applies. If F^j(C) has a completed forbidden ones-run of length 1 mod3, where j is the number of layers ABOVE the first nonzero digit, then the pair (0,3) at that first nonzero digit merges before the end of the pulse. The reason is triangularity: earlier digits agree with the reference, so that named digit receives exactly F^j(C) with its seam zeros; the [exact four-state ordered-pair run theorem](https://github.com/eliottcassidy2000/math/blob/b285b13256e0ea68b66511a61bd5b714f54ce460/research/euclid-rule30-recurrent-run-language-exact-pair-return-counts.md) collapses on an illegal completed run. First nonzero digits of recurrent states are 3. No earlier mismatch can reappear. Thus every such ordinary trajectory either reaches zero or strictly decreases its tail width. This also shrinks trajectories that land at the reject mark, so the phase-safety condition is indispensable.

Direct one-sided forward Rule30 iteration verifies a completed forbidden run for each j=1..2000. For j<=383 the first terminating zero of a forbidden run never lies beyond index30 (and through j=2000 never beyond44). This is much stronger than testing legality solely at the far end of a pulse, but remains a finite condition.

Combine both results for K<=384. Starting from any <=23 ordinary states outside the reject basin, first use safe zero padding to reach recurrence (cannot merge with the mark from outside its basin). Choose one of the 24 wait residues avoiding the two bad phases, apply C_K, then pad to recurrence again. Support cardinality cannot increase and the maximum tail width of nonzero ordinary states strictly decreases each time. The mark stays fixed. After at most K iterations all ordinary states are zero. No new pulse search, random trials or assumption of phase independence is needed. The guarantee is also valid for larger supports whenever the exact singleton-class union remains proper at each stage.

This proves that the 23-state residual appearing in the depth384 repair is a robust structural threshold, not a coincidental count. It does not yet prove that the initial Y pulse always reaches a small safe residual, nor that the two bad states exhaust arbitrary depths, nor that F never returns to the legal language. Those are now separate exact targets for a uniform proof.

## Replay

The bank constructor uses the published birth-necklace recurrence. Independent column-major 32-way bitplane evaluation of C follows every named state; the final bad-basin test checks the absence of all lower bits and presence of at least one top bit. The 384 replay covers all 43,826 recurrent states, and direct small birth tests check both period24 witnesses.

```javascript
const C="11111011111101110111011011111001100000111111000111000111";
function bank(K){
const G=(y,s)=>((y^+(s!==0))<<1)|(s>>1);
function canon(w){const n=w.length,ww=w+w;let i=0,j=1,k=0;while(i<n&&j<n&&k<n){if(ww[i+k]===ww[j+k]){k++;continue}if(ww[i+k]>ww[j+k]){i+=k+1;if(i===j)i++}else{j+=k+1;if(i===j)j++}k=0}return ww.slice(Math.min(i,j),Math.min(i,j)+n)}
function lifts(w){let out=new Set;for(let s=0;s<4;s++){let a=s,z="";for(let j=0;j<4*w.length;j++){a=G(+w[j%w.length],a);z+=a>>1;if((j+1)%w.length===0&&a===s){out.add(canon(z));break}}}return [...out]}
 const shift=BigInt(K),mask=(1n<<shift)-1n,steps=[];for(let s=1;s<K;s*=2)steps.push(BigInt(s));
 function T(s,y,j){if(j!==K)throw Error("only full depth");let l=s&mask,h=s>>shift,q=(l|h)^BigInt(y);for(let a of steps)q^=q<<a;return h|((q&mask)<<shift)}
 let frontier=["1"],all=[{w:"1",b:1}],P=1,L=3,stats=[{j:1,R:2,P,L}];let count=2;
 for(let b=2;b<=K;b++){L+=3*P;let N=new Set();for(let w of frontier)for(let v of lifts(w))N.add(v);frontier=[...N];for(let w of frontier){all.push({w,b});count+=w.length;P=Math.max(P,w.length)}stats.push({j:b,R:count,P,L})}
 let R=[0n];for(let {w,b} of all){let s=0n,word=[...w].map(Number),p=w.length;for(let j=0;j<b;j++){let i=K-1-j;s|=BigInt(word[(p-2%p)%p])<<BigInt(i);s|=BigInt(word[p-1])<<BigInt(K+i);word=word.map((a,t)=>a^(word[(t-1+p)%p]|word[(t-2+2*p)%p]))}
 for(let i=0;i<p;i++){R.push(s);s=T(s,0,K)}}
 if(new Set(R).size!==count)throw Error("bank duplicate");
 return {K,R,L,P,T,stats,mask,shift}
}
function raw(y,k){let x=0n;for(let i=0;i<y.length;i++)if(y[i]==="1")x|=1n<<BigInt(i);for(let j=1;j<k;j++)x^=(x<<1n)|(x<<2n);let bits=x.toString(2).split("").reverse().map(Number);while(bits.length<y.length+2*k-2)bits.push(0);return bits}
function atlas(K){let B=bank(K),{R,T,mask,shift}=B,mark=(1n<<BigInt(K-1))|(1n<<BigInt(2*K-1)),W=raw(C,K),seen=new Set(),bad=new Set(),n=R.length,nw=Math.ceil(n/32),L=new Uint32Array(K*nw),H=new Uint32Array(K*nw),nib=Math.ceil(K/4);
for(let i=0;i<n;i++){let a=(R[i]&mask).toString(16).padStart(nib,'0'),b=(R[i]>>shift).toString(16).padStart(nib,'0'),g=i>>>5,v=1<<(i&31);for(let j=0;j<nib;j++){let x=parseInt(a[nib-j-1],16),y=parseInt(b[nib-j-1],16);if(!(x|y))continue;for(let r=0;r<4&&4*j+r<K;r++){let k=g*K+4*j+r;if(x>>r&1)L[k]|=v;if(y>>r&1)H[k]|=v}}}
let m=mark;for(let b of W){m=T(m,b,K);for(let g=0;g<nw;g++){let z=b?-1:0;for(let j=g*K,end=j+K;j<end;j++){let a=H[j];z^=(L[j]|a);L[j]=a;H[j]=z}}}if(m!==mark)throw Error("mark");for(let g=0;g<nw;g++){let equal=L[g*K+K-1]|H[g*K+K-1];for(let j=g*K;j<g*K+K-1;j++)equal&=~(L[j]|H[j]);for(let t=0;t<32&&g*32+t<n;t++)if(equal>>>t&1)bad.add(R[g*32+t])}if(!bad.has(mark))throw Error("mark absent");
let hist={},allBad=[],maxBad=0,classes=[];for(let s of R){if(seen.has(s))continue;let cyc=[],u=s;do{seen.add(u);cyc.push(u);u=T(u,0,K)}while(u!==s);if(s===mark)continue;let bits=cyc.map(x=>bad.has(x)?1:0),b=bits.reduce((a,x)=>a+x,0),p=cyc.length;hist[p+":"+b]=(hist[p+":"+b]??0)+1;if(b===p)allBad.push([p,String(s)]);if(b)classes.push([p,b,bits.join('')]);maxBad=Math.max(maxBad,b/p)}
let names=[...bad].filter(s=>s!==mark).map(s=>{let v=(s&mask)|(s>>shift),tail=K-((v&-v).toString(2).length-1),j=BigInt(K-tail);return {tail,l:((s&mask)>>j).toString(16),h:((s>>shift)>>j).toString(16)}});return {K,n,names,bad:bad.size-1,period:B.P,hist,allBad:allBad.slice(0,4),allBadCount:allBad.length,maxBad,classes:classes.slice(0,10)}}
const result=atlas(384);if(result.n!==43826||result.bad!==2||result.allBadCount!==0)throw Error('atlas');console.log(result);
const names=[[29,"14b4b56b","14545555"],[38,"3a54eb14eb","29ccaaf355"]];
for(let [K,l,h] of names){let B=bank(K),s=BigInt("0x"+l)|(BigInt("0x"+h)<<BigInt(K)),m=(1n<<BigInt(K-1))|(1n<<BigInt(2*K-1)),z=s,p=0;do{z=B.T(z,0,K);p++}while(z!==s&&p<100);for(let y of raw(C,K))z=B.T(z,y,K);if(!B.R.includes(s)||z!==m||p!==24)throw Error("birth witness")}
```

Forward completed-run scan (standalone):

```javascript
let C="11111011111101110111011011111001100000111111000111000111",w=C,first=[],none=[];for(let j=1;j<=2000;j++){let a=w+'00';w=[...a].map((v,i)=>+v^(+(a[i-1]??0)|+(a[i-2]??0))).join('');let p=0,k=-1;for(let i=0;i<w.length;i++){if(w[i]==='1')p++;else{if(p%3===1){k=i;break}p=0}}if(k<0)none.push(j);first.push(k)}console.log({none,firstMax384:Math.max(...first.slice(0,383)),firstMax2000:Math.max(...first),at:first.indexOf(Math.max(...first))+1});
```

## Historical bridges

* [March S20gi progressive streaming tiling codec](https://github.com/eliottcassidy2000/math/commit/6ce661e8549987a235a4466d3f6e7dea62e1f72f) retains the actual lower-layer prefix through size change; the bad-basin embedding here similarly preserves a named state, not just its count.
* [June S575 endpoint-cover circuit positivity](https://github.com/eliottcassidy2000/math/commit/8cdeff61b56049e1a676d1ff0f6ff4a71d6e321e) distinguishes an exact endpoint cover from a density bound. Here the full union of 24 forbidden classes, not the number of recurrent orbits, is the obstruction to a common safe wait.
* [July LEM-007 resonance discrepancy](https://github.com/eliottcassidy2000/math/blob/1d21bfd281d2857d6ff6f1713d8703961c49c9eb/01-canon/theorems/LEM-007-energy-variance-bridge-covering-floor.md) preserves relative phase differences. Here the relative offsets of the two bad phases are the literal union inputs; the 48-period bulk disappears only because its entire orbit bank passed the replay.

No center-column prize or infinite selective reset theorem is asserted.

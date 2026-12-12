# Prime half-gap cones capped at six are ternary by depth 51

**Proved for actual prime blocks.** For consecutive primes above 19 with ordinary gaps at most 12, every half-gap apex of depth 51 or later is in \(\{0,1,2\}\). There is a fully residue-admissible depth-50 word with apex 3. Thus the cutoff is sharp for residue admissibility, not known to be attained by actual consecutive primes. Getting these cap-six blocks from ternary to binary remains open here.

This extends [Cauchy's cap-six strict drop](https://github.com/eliottcassidy2000/math/commit/88099f219f95fe1f7a29dd7993377497559e331c): all values from row 3 on are at most 4, and all from row 28 on are at most 3, for primes above 17. The new idea is to enumerate a long shifted row **from an anchored 4**, whose cone is much more restricted than an arbitrary raw word.

## Backward alternatives

Suppose an apex at depth 51 equals 3. In row 28 the entire ancestor segment is in \(\{0,3\}\) by maximum rigidity, as in [Chase–Hunter–Tao's parentage lemma](https://arxiv.org/abs/2607.08712). Trace this segment backward. As long as the parent is \(\{0,3\}\)-valued, continue; otherwise all adjacent parent coefficients are congruent modulo 3, and the parent alphabet, bounded by 4, has to be \(\{1,4\}\). A single-valued parent cannot produce the nonzero 3. Thus either the row-3 ancestor remains in \(\{0,3\}\), or some row \(r\), \(3\le r\le27\), consists of \(\{1,4\}\) on the entire corresponding window and contains at least one 4.

The first alternative has raw-cone depth at most 40 even on the wheel through 11. To check it, use the current residue and the last three half-gaps as the state; append a legal gap only when the four-gap window has third difference in \(\{0,3\}\). This is a finite acyclic path graph, since the ordered odd wheel has a 14-gap between its eligible points 113 and 127 in every period and no permitted 12-gap can cross it. The replay computes the exact largest path length from each state. The same acyclicity applies to the anchored extensions below.

## Anchoring and extending the shifted row

Fix one 4 in the shifted row \(r\). Its raw apex cone has \(r+1\) gaps, and its row-3 ancestor is in \(\{0,4\}\), by the same maximum rigidity with the cap four. Enumerate raw words on wheel 11 with that property, and keep a word as an anchor if the emitted row-3 binary mask has odd Pascal read at depth \(r-3\). This is the same graph used for the cap-four bound, but now all 4-witnesses for \(3\le r\le27\) are retained. Lift each anchor to the wheel through 17, checking every point of the whole raw anchor.

From each fixed anchor, compute the longest legal extension in each direction. The state comprises the endpoint residue and the \(r\) nearest gaps in inside-to-outside reversed order as appropriate; an extension is legal exactly when the next length-\((r+1)\) window has apex 1 or 4. Left and right extensions can be combined independently on the fixed wheel: no length-\((r+1)\) window can cross both ends of a length-\((r+1)\) anchor. Their maximum lengths are upper bounds, and exact-length prefixes of those extensions reconstruct every candidate raw cone.

At depth 51 this emits 188 wheel paths and 188 distinct raw words. **Every one** covers all residues modulo 19 in its partial sums, so none can be a prime block above 19. No primality testing or assumptions on the distribution of gap words are used. The code also checks depths 52–54; row-51 exclusion already implies the asserted bound at all later depths by contraction in \(\{0,1,2\}\).

## Sharpness in the residue model

At depth 50 there are two fully admissible survivors with actual integer apex 3. One normalized gap word is
\[
 \texttt{512163212616323451654543233636163665436545165454323}.
\]
Its ordinary span is 382. Testing the 52 marked positions against odd primes through 47 suffices for all residue admissibility checks. The code computes its literal apex. This does not claim the pattern occurs in the primes (it would occur as a consecutive block under the usual prime \(k\)-tuple conjecture after CRT forces the unwanted intermediate sites composite).

## Exact replay


```js
const P=[3,5,7,11],W=1155,OK=new Uint8Array(W);
for(let x=0;x<W;x++)OK[x]=+P.every(p=>x%p);
const ring=(x)=>(x%W+W)%W;
function apex(a){const b=a.slice();for(let n=b.length-1;n>=1;n--)for(let j=0;j<n;j++)b[j]=Math.abs(b[j]-b[j+1]);return b[0];}
const rmax=27,seeds=Array.from({length:rmax+1},()=>[]);
function run(x,p,w,pulse){
 if(w.length>3&&apex(w.slice(-4))>0&&apex(w.slice(-4))!==4)throw Error('seed');
 if(w.length>3){
  const k=w.length-4,z=apex(w.slice(-4))===4?1:0;
  pulse|=z<<k;
  let s=0;for(let h=k;;h=(h-1)&k){s^=(pulse>>>h)&1;if(h===0)break;}
  if(s)seeds[w.length-1].push([x,p,w.slice()]);
 }
 if(w.length===rmax+1)return;
 for(let g=1;g<=6;g++){const y=ring(p+2*g);if(OK[y]){
  w.push(g);
  if(w.length<=3||[0,4].includes(apex(w.slice(-4))))run(x,y,w,pulse);
  w.pop();
 }}
}
for(let x=0;x<W;x++)if(OK[x])run(x,x,[],0);

const PP=[...P,13,17],WW=PP.reduce((a,b)=>a*b,1);
const GO=new Uint8Array(WW);for(let x=0;x<WW;x++)GO[x]=+PP.every(p=>x%p);
const rr=x=>(x%WW+WW)%WW;
let banks=[];
for(let r=3;r<=rmax;r++){
 const cache=new Map(),acache=new Map();
 function choices(p,a,dir){
  const out=[],w=a.join("");
  for(let g=1;g<=6;g++){
   const y=rr(p+2*g*dir);if(!GO[y])continue;
   const seq=[g,...a],s=g+w;
   let t=acache.get(s);if(t===undefined){t=apex(seq);acache.set(s,t);}
   if(t===1||t===4)out.push([y,seq.slice(0,r),g]);
  }return out;
 }
 function ext(p,a,dir){
  const k=p+':'+dir+':'+a.join('');if(cache.has(k))return cache.get(k);
  let n=0;for(const [y,b] of choices(p,a,dir))n=Math.max(n,1+ext(y,b,dir));
  cache.set(k,n);return n;
 }
 const anchors=[];
 for(const [x,unused,g] of seeds[r]){
  let u=0;const s=[0];for(const h of g){u+=2*h;s.push(u);}
  for(let z=x;z<WW;z+=W)if(s.every(t=>GO[rr(z+t)])){
   const L=g.slice(0,r),R=g.slice(1).reverse(),p=rr(z+u);
   const l=ext(z,L,-1),h=ext(p,R,1);if(r+l+h>=41)anchors.push({z,g,L,R,p,l,h});
  }
 }
 banks.push({r,choices,ext,anchors});
}
function admit(g){
 for(const p of [19,23,29,31,37,41,43,47,53,59].filter(p=>p<=g.length+1)){
  let x=0,s=new Set([0]);for(const h of g){x=(x+h)%p;s.add(x);}
  if(s.size===p)return false;
 }return true;
}
function noShift3(){
 const mem=new Map();function go(p,a){
  const key=p+':'+a.join('');if(mem.has(key))return mem.get(key);
  let m=0;for(let g=1;g<=6;g++){
   const y=ring(p+2*g);if(!OK[y])continue;
   if([0,3].includes(apex(a.concat(g))))m=Math.max(m,1+go(y,[a[1],a[2],g]));
  }mem.set(key,m);return m;
 }
 let best=0;for(let x=0;x<W;x++)if(OK[x])for(let a=1;a<=6;a++)if(OK[ring(x+2*a)])for(let b=1;b<=6;b++)if(OK[ring(x+2*(a+b))])for(let c=1;c<=6;c++)if(OK[ring(x+2*(a+b+c))])best=Math.max(best,2+go(ring(x+2*(a+b+c)),[a,b,c]));
 return best;
}
if(noShift3()!==40)throw Error('no-shift path');
for(let d=54;d>=50;d--){
 let raw=0,words=new Set(),legal=0,ans=0,first;
 for(const {r,choices,ext,anchors} of banks){
  function iterate(p,a,dir,t,seq,fn){
   if(!t){fn(seq);return;}
   for(const [q,b,g] of choices(p,a,dir))if(ext(q,b,dir)>=t-1){
    seq.push(g);iterate(q,b,dir,t-1,seq,fn);seq.pop();
   }
  }
  for(const {z,g,L,R,p,l,h} of anchors)if(r+l+h>=d){
   for(let j=Math.max(0,d-r-h);j<=Math.min(l,d-r);j++)
    iterate(z,L,-1,j,[],pre=>iterate(p,R,1,d-r-j,[],suf=>{
     const G=pre.slice().reverse().concat(g,suf);
     const str=G.join('');raw++;
     if(words.has(str))return;
     words.add(str);if(d===51){ let x=0,S=new Set([0]);for(const h of G){x=(x+h)%19;S.add(x);}if(S.size!==19)throw Error('depth 51 prime 19'); }
     if(!admit(G))return;
     legal++;
     if(apex(G)===3){ans++;first??=str;}
    }));
  }
 }
 console.log({d,raw,words:words.size,legal,ans,first});
 const expected={54:[36,36,0,0],53:[108,108,0,0],52:[134,134,0,0],51:[188,188,0,0],50:[288,286,2,2]};
 if(String([raw,words.size,legal,ans])!==String(expected[d]))throw Error('census');
}

```

# Single-contact runs raise the four-prime height-band rate

Use a tape of alternating blocks \(A^{1+12a}B^{1+12b}\) in the ten-vertex physical \(+2\) switch. Both runs may now be as short as one contact. The full higher-lift dial at \(2,3,5,7\) survives, even though the forward state is no longer constant modulo four. For any fixed small reserve fraction \(\eta>0\), at every sufficiently large order \(N\) this gives
\[
 \Omega_\eta\big(2^{(1-\eta)cN}\big)
 \quad\text{separated bands with the same four low residue classes},\qquad
 c=\tfrac12\log_2(1/z)=0.1150712193\ldots,
 \quad z+z^{12}=1 .
\]
There is no polynomial loss. Each band carries the simultaneous higher-lift menu up to the linear boundary reserve. This improves the [two-contact rate](https://github.com/eliottcassidy2000/math/blob/22fd1d27c44c02f41f277a46dbc1eb8ba1b79968/05-knowledge/results/kaczynski_chan_pak_joint_prime_neutral_run_compositions_20261211.md), approximately \(0.09050\) bits/vertex before reserves. This is packing of bands, not arbitrary height placement or control of the common low classes.

## A finite state *set* replaces neutrality

Take \(k\) blocks, \(k\equiv2\bmod1260\); all prefixes of a given length \(d=2k+12m\) use the same block count and total extension \(m=\sum(a_i+b_i)\), or may vary \(k\) over the qualifying counts for that length. In the [labelled-bin automaton](https://github.com/eliottcassidy2000/math/blob/e80e972552b583a676582983fe66c6b785717790/05-knowledge/results/kaczynski_chan_pak_joint_2357_prime_address_20261211.md), any one-letter transfer is the sum of commuting idempotents (one per bin), and is split by integral projections into eigenvalues \(0,\ldots,4\). Thus the run transfer for a run of length \(1+12a\) depends, modulo any of \(4,3,5,7\), only on whether \(a=0\) or \(a>0\). Modulo the three odd moduli there is no dependence at all. Modulo four the eigenvalue two retains a single digit at length one; the four possible block transfers must all be kept.

The exact replay starts with the empty state, applies all four choices for two blocks, and checks periodicity of the resulting sets under iteration. Their sizes modulo \(4,3,5,7\) are respectively \(8,1,1,1\), with periods dividing \(4,9,10,21\), so \(k\equiv2\bmod1260\) always returns to these same sets. No assumption of independence between the four modular states is needed.

Append \(B^{48}\), then a guard of length \(g\) equal to 0 or 1 (a B when present), then the variable \(A^rB^s\) dial. At phase \(\ell=N-10-d\bmod12\), use \(g=\ell\bmod2\), \(r\equiv0\bmod12\), \(s\equiv\ell-g\bmod12\). For every one of the finite states at this phase, the exact derivative test for a 12-step boundary move gives valuations \((6,2,1,1)\). To check this, form the backward difference column using \(r_0=36,\ s_0=48+\ell-g\), reduce modulo \((128,27,25,49)\), and divide its entries by \((32,9,5,7)\). Apply \(B^{48+g}\) to each forward state and dot with this column. The resulting sets are the singletons recorded in the replay; the dyadic one is always \(2\bmod4\) and the other three never vanish. By the cited difference-quotient argument this verifies every higher lift with sufficient run lengths. For the full low classes, pigeonholing loses at most \(64\cdot9\cdot5\cdot7\) across all tapes. Fix the same baseline boundary lengths at each order and length; the low classes do not change when the boundary dial is moved in 12-step increments.

## The first differing run still wins

Let \(q=3/4\) and \(u_i=q^i/4\), indexing from zero. Changing a single B to A increases \(P_1+P_2\) by an amount in \([u_i,3u_i]\), independent of the other letters: the one-bin success changes exactly by \(u_i\) and either of the two specified bins can supply the additional change (union bound). At the first differing index \(i\), one tape has A and the other B. For at least the next eleven positions they cannot disagree in the opposite direction: the longer of the first differing runs lasts twelve extra positions. This holds both when the differing run is A and when it is B. Therefore the leading read of the A-winner exceeds the other by at least
\[
 (1-12q^{12})u_i.
\]
This is a positive constant times \(q^d\) for equal length-\(d\) tapes, even if all later boundaries are shifted.

For the actual normalized Hamilton count, the degree-four part is \(2832(P_1+P_2)\) up to the usual suffix error. A first-A success can be added after the head only if its bin missed all of the head and the 48 B's. The final B run of length \(s\ge d+48\) makes nonemptiness and the terminal-letter tests automatic except with probability at most \(4q^s\). Contributions of lower degree, divided by \(4^{N-10}\), are bounded by the sum of their coefficients times \(q^{N-10}\). The source coefficients and these bounds give total error at most \(120000q^{d+48}\) per count. This is far smaller than the height gap, uniformly over the boundary dial. Thus not only the baseline centers but all the bands and their physical \(+2\) mates are disjoint for large \(d\).

## Counting without a square-root loss

For fixed \(k,m\) there are \(\binom{m+2k-1}{2k-1}\) words. Put \(\rho=z^{12}=1-z\). The probability that \(2k\) independent geometric counts with masses \((1-\rho)\rho^j\) sum to \(m\) is this binomial times \(z^d\). For \(d\) large, choose \(d\equiv4\bmod12\) within \(O(1)\) below \((1-\eta)(N-10)/2\). All qualifying \(k\equiv2\bmod1260\) give integral \(m=(d-2k)/12\). Consider an interval of \(k\)'s of width a fixed constant times \(\sqrt d\) around the solution of \((d-2k)/12=2k\rho/(1-\rho)\). There are \(\Theta(\sqrt d)\) qualifying values. For each, \(m\) is within \(O(\sqrt k)\) of its mean and Stirling gives mass \(\Theta(d^{-1/2})\) uniformly. Summing over those disjoint run counts cancels the square-root loss. Pigeonholing the low classes costs only a constant, and the remaining length after the length-\(d\) head and terminal seal leaves \(\Omega_\eta(N)\) boundary slots. This proves the rate and the four-prime menu simultaneously.

## Exact replay

The compiler is the source's 36-term unsigned bin certificate. The script verifies the four state-set periods, all twelve order phases and 554 exact adjacent height comparisons.

```js
console.log((()=>{

const coeff=[[[0,1,0,1],772],[[1,1,0,1],1396],[[0,0,0,1],1060],[[1,0,0,1],2328],[[0,2,0,0],1224],[[1,2,0,0],1800],[[0,1,0,0],4590],[[1,1,0,0],8574],[[0,0,0,0],3129],[[1,0,0,0],6551],[[0,1,1,1],258],[[1,1,1,1],256],[[0,0,1,1],308],[[1,0,1,1],434],[[0,2,1,0],1396],[[1,2,1,0],1248],[[0,1,1,0],4225],[[1,1,1,0],5580],[[0,0,1,0],2358],[[1,0,1,0],3557],[[2,1,0,1],624],[[2,0,0,1],1580],[[2,2,0,0],576],[[2,1,0,0],4560],[[2,0,0,0],4190],[[2,0,1,1],128],[[2,1,1,0],1560],[[2,0,1,0],1256],[[3,0,0,1],312],[[3,1,0,0],576],[[3,0,0,0],768],[[0,0,2,0],226],[[1,0,2,0],176],[[0,1,2,0],434],[[1,1,2,0],256],[[0,2,2,0],128]];
function compiler(data,mod){
let S=0, parts=[], ways=[[],[]], init=[],fin=[];
for(const [type,c] of data){let bins=type.flatMap((n,j)=>Array(n).fill(j)), rad=bins.map(x=>x===3?3:2),len=rad.reduce((a,b)=>a*b,1),acc=1,idx=rad.map(r=>{let old=acc;acc*=r;return old});init.push(S);fin.push([S+len-1,c%mod]);
for(let z=0;z<len;z++)for(let x=0;x<2;x++){let out=[];for(let i=0;i<bins.length;i++){let k=Math.floor(z/idx[i])%rad[i],t=bins[i],a=x===0;let q=t===0?1:t===1?(a||k?1:-1):t===2?(a?0:1):(a?1:k?2:-1);if(q>=0)out.push(S+z+(q-k)*idx[i])}ways[x][S+z]=out}
S+=len;}
const start=()=>Uint8Array.from({length:S},(_,i)=>init.includes(i)?1:0);
const end=()=>{let v=new Uint8Array(S);for(let [i,c] of fin)v[i]=c;return v};
const row=(v,x)=>{let o=new Uint8Array(S);for(let i=0;i<S;i++)if(v[i])for(let j of ways[x][i])o[j]=(o[j]+v[i])%mod;return o};
const col=(v,x)=>Uint8Array.from({length:S},(_,i)=>ways[x][i].reduce((a,j)=>a+v[j],0)%mod);
const rows=(v,w)=>[...w].reduce((a,c)=>row(a,+(c==="B")),v);
const cols=(v,w)=>[...w].reverse().reduce((a,c)=>col(a,+(c==="B")),v);
const dot=(v,w)=>v.reduce((a,t,i)=>a+t*w[i],0)%mod;
return {S,start,end,row,col,rows,cols,dot,read:v=>init.reduce((a,i)=>a+v[i],0)%mod};
}

const mods=[4,3,5,7], large=[128,27,25,49], scales=[32,9,5,7],periods=[4,9,10,21];
const words=[0,12].flatMap(a=>[0,12].map(b=>"A".repeat(1+a)+"B".repeat(1+b)));
const run=(C,V)=>{const out=new Map();for(const v of V)for(const w of words){const z=C.rows(v,w);out.set(z.join(""),z);}return [...out.values()];};
const sig=V=>V.map(v=>v.join("")).sort().join("|");
const small=mods.map(m=>compiler(coeff,m)),big=large.map(m=>compiler(coeff,m));
const state=small.map((C,i)=>{
 const v=run(C,run(C,[C.start()]));let x=v;
 for(let j=0;j<periods[i];j++)x=run(C,x);
 if(sig(v)!==sig(x)||v.length!==(i===0?8:1))throw Error("bad period");
 return v;
});
let table=[];
for(let l=0;l<12;l++){
 const g=l%2?"B":"",u=0,v=l-(l%2);
 const out=big.map((C,i)=>{
  const before=C.cols(C.end(),"A".repeat(36+u)+"B".repeat(48+v));
  const after=C.cols(C.end(),"A".repeat(48+u)+"B".repeat(36+v));
  const d=Uint8Array.from(after,(x,j)=>{let y=(x-before[j]+large[i])%large[i];if(y%scales[i])throw Error("vector scale");return y/scales[i];});
  const A=small[i],res=[...new Set(state[i].map(x=>A.dot(A.rows(x,"B".repeat(48)+g),d)))];
  if(res.some(x=>i===0?x!==2:x===0))throw Error("read");
  return res;
 });
 table.push([l,g,u,v,out]);
}
const q=.75;
function tail(words){
 const n=words.length;
 if(n<2)return 0;
 let vals=words.map(v=>{
  const p=[];
  let z=0n,d=v.length;
  for(let j=0;j<d;j++)if(v[j]==="A"){
   z+=6n*3n**BigInt(j)*4n**BigInt(d-j-1);
   for(const i of p)z+=3n**BigInt(j-i)*2n**BigInt(i)*4n**BigInt(d-j);
   p.push(j);
  }
  return [v,z];
 }).sort((a,b)=>a[0]<b[0]?-1:1);
 for(let j=1;j<n;j++){
  let i=0;while(vals[j-1][0][i]===vals[j][0][i])i++;
  if(50n*(vals[j-1][1]-vals[j][1]) < 42n*3n**BigInt(i)*4n**BigInt(vals[j][0].length-i))throw Error("height sign");
 }
 return n-1;
}
let comparisons=0;
for(let k=2;k<=5;k++)for(let a=0;a<=3;a++){
 const words=[];function rec(v,i,t){
  if(i===2*k){if(t===0)words.push(v);return;}
  for(let z=0;z<=t;z++)rec(v+(i%2?"B":"A").repeat(1+12*z),i+1,t-z);
 }rec("",0,a);comparisons+=tail(words);
}
return {states:state.map(x=>x.length),table,comparisons};
})());
```

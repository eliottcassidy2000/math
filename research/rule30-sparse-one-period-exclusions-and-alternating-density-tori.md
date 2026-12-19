# Actual Rule 30: exclusions with sparse ones, and tori showing the alternating-density obstacle

The stationary center of the **one-cell Rule 30 impulse** cannot eventually repeat any periodic pattern formed by concatenating the indicated blocks. A block consists of a zero run followed by a pulse.

| Allowed pulses in the same repeated pattern | Required zeros before each pulse |
|---|---:|
| 1 | at least 10 |
| 11 or 1111, in any mixture | at least 8 |
| 1011 or 1101, in any mixture | at least 10 |
| 1111 only | at least 7 |
| 1011 only | at least 9 |

Also excluded are repetitions of 0^6·11 and 0^7·1011. These are actual center-period exclusions, in the complementary sparse-one direction to [Shannon's sparse-zero families](https://github.com/eliottcassidy2000/math/blob/89d26b7d637f7a994d5f491520cfea4bb72aabd4/research/rule30-excludes-sparse-zero-center-period-families.md). Alternation itself remains open. In fact there are explicit whole-line Rule 30 solutions with an alternating center attaining **both** known retained density endpoints 1/10 and 1/4. No stronger density bound can follow merely by increasing a free-boundary right strip.

## Actual exclusion: follow recurrent macro states, not independent time phases

In a six-site right strip let R₀ and R₁ be the Boolean transition relations on 64 states, with the input center fixed and the seventh site free. A macro edge for block w uses their ordered product. Build the union of the allowed block relations. Any infinite path of actual macro states eventually stays in a single recurrent strongly connected component. At an inner phase t of a given block, possible strip states are precisely those that can be reached by its prefix from some state of the component and can complete its suffix into that same component. The replay checks that the retained bit c=0 ? site1 : 0 is **constant** on each such phase and component. It need not be the same mask in different components.

The tests are genuinely finite for arbitrarily long zero runs. The Boolean relation satisfies R₀^13=R₀^17; hence it repeats with period 4 from exponent 13 onward. Check each zero length from its stated cutoff through 32. For an arbitrary n≥29 use the representative r in [29,32] with the same residue modulo 4. The full macro relation is the same. In the zero run, an internal phase has prefix R₀^t and suffix beginning with R₀^(n−t). If either exponent is below 13 keep that exponent unchanged in the representative. If both are at least 13, choose a representative phase in [13,r−13] with the same residue as t, which exists since this interval has at least four integers. Both relations then match. Pulse phases are unchanged apart from translation. Thus the finite SCC and phase-label check covers every allowed block.

For a periodic center made of these blocks, the maximal long zero runs identify the same block decomposition in every repeat. The observed mask must therefore be eventually periodic along with the center once the actual macro path stays in its component. The Rule 30 left inverse then contradicts the moving outer edge of the impulse: the center and masked right bits determine the immediate left column for all future times, and induction determines every farther left column. Two period-shifted start times would have identical left half-rows. Their occupied leftmost sites are at distinct distances, namely the two start times.

## Alternating center: global periodic examples

If a spacetime solution is periodic in time with period p, each spatial column is a p-bit word. For a neighboring pair (L,C), move one site left by the deterministic map

    (L,C) ↦ (rot(L) XOR (L OR C), L),

where rot makes the value at time t be the old value at time t+1. A whole-line time-periodic solution must use pairs on a cycle of this finite map: any infinite predecessor chain in a finite functional graph lies in a cycle. Conversely a cycle gives a valid whole-line spacetime torus.

Enumerate the odd ticks in the first right column, forcing the even ticks to be one followed by g zeros and fixing the center to alternate 0,1. For g=1,2,4 the map closes after **7, 84, 155** spatial steps respectively at temporal periods **4,6,10**, with first-right word bitmasks **3,11,139** (time-zero bit least significant). At g=3 there is no such torus with time period 8, which does not rule out longer periods. The g=1 and g=4 tori give densities 1/4 and 1/10 and obey *every* finite strip constraint, not just those through the [six-column gap check](https://github.com/eliottcassidy2000/math/blob/e32f59574db152ea971a510809312f238f9e3bd5/research/rule30-period-two-six-column-gap-language.md). They are not singleton orbits. To rule out alternation in the singleton at those densities, the moving finite-support boundary would have to enter the argument, not simply a larger local strip.

Archive connections: [204's several suffix routes](https://github.com/eliottcassidy2000/math/blob/f659b8ae0609c88e195e24fe032ce8bb986cd54e/research/gauss-gilbreath-cut204-three-suffix-routes.md) suggest keeping a whole recurrent family rather than mixing labels across routes; [Rule 150 whole-language periods](https://github.com/eliottcassidy2000/math/blob/b3d8972d9b2887c05c6df679d95487e16a8d3b2d/research/rule150-whole-language-periods-and-exact-lag-densities.md) distinguish an actual period from a small disagreement density; [the finite probe overlap enumeration](https://github.com/eliottcassidy2000/math/blob/6f3b735acc35c7cec4b237a58de21ddc9c58333a/research/wolfram-shortest-linear-rule-probes-distance-three-four.md) suggests using the exact finite map in the direction in which it is deterministic.

## Standalone replay

~~~js

function trans(w){
 const N=1<<w,P=N-1,F=(s,c,e)=>(((s<<1)|c)^(s|((s>>1)|(e<<(w-1)))))&P;
 const id=Array.from({length:N},(_,i)=>1n<<BigInt(i)),V=Array.from({length:2},(_,c)=>Array.from({length:N},(_,s)=>id[F(s,c,0)]|id[F(s,c,1)]));
 const mul=(A,B)=>A.map(m=>{let out=0n;for(let i=0;i<N&&m;i++,m>>=1n)if(m&1n)out|=B[i];return out;});
 const pow=(b,e)=>{let r=id,a=V[b];for(let i=0;i<e;i++)r=mul(r,a);return r;};
 const same=(a,b)=>a.every((x,i)=>x===b[i]);
 return {N,id,V,mul,pow,same};
}
function patternFamily(w){
 const {N,id,V,mul,pow,same}=trans(w), ret=[];
 for(let b=0;b<2;b++){
  let R=id,S=[],h=0,j=0;
  for(;j<120;j++){let i=S.findIndex(c=>same(R,c));if(i>=0){h=j-i;j=i;break;}S.push(R);R=mul(R,V[b]);}
  ret.push([b,j,h]);
 }
 return ret;
}

function sparseFamily(w, patterns){
 const {N,id,V,mul,pow}=trans(w);
 const P=patterns.map(pat=>{
   const p=pat.length,suf=Array(p+1);suf[p]=id;
   for(let i=p-1;i>=0;i--)suf[i]=mul(V[+pat[i]],suf[i+1]);
   return {pat,suf};
 });
 let R=Array(N).fill(0n);for(const {suf} of P)for(let i=0;i<N;i++)R[i]|=suf[0][i];
 let C=[...R];for(let k=0;k<N;k++)for(let i=0;i<N;i++)if(C[i]&id[k])C[i]|=C[k];
 const comps=[],seen=new Set();
 for(let i=0;i<N;i++)if(!seen.has(i)&&(C[i]&id[i])){
  let set=[],bits=0n;for(let j=0;j<N;j++)if((C[i]&id[j])&&(C[j]&id[i])){set.push(j);seen.add(j);bits|=id[j];}
  comps.push({set,bits});
 }
 let bad=[];
 for(const {pat,suf} of P){let pre=id;
  for(let t=0;t<pat.length;t++){
   if(pat[t]==="0")for(const c of comps){
    let u=0n;for(const i of c.set)u|=pre[i];
    let r=0;for(let x=0;x<N;x++)if((u&id[x])&&(suf[t][x]&c.bits))r|=1<<(x&1);
    if(r===3)bad.push([pat.length,pat.slice(29),t]);
   }
   pre=mul(pre,V[+pat[t]]);
  }
 }
 return {groups:comps.map(x=>x.set.length),bad};
}
function spatial(g, mult=1, word=null){
 const p=2*(g+1)*mult,P=(1<<p)-1, evenMask=Array.from({length:p/2},(_,i)=>1<<(2*i)).reduce((a,b)=>a|b,0),center=P^evenMask;
 const seedBits=word??Array.from({length:mult},(_,i)=>1<<(2*(g+1)*i)).reduce((a,b)=>a|b,0), succ=(L,C)=>[(((L>>>1)|(L<<(p-1)))^(L|C))&P,L];
 let ans=[];
 for(let odd=0;odd<1<<(p/2);odd++){
 let right=seedBits;for(let j=0;j<p/2;j++)if(odd>>j&1)right|=1<<(2*j+1);
 let L=center,C=right,V=new Set();
 for(;;){const k=L*(1<<p)+C;if(V.has(k)){if(L===center&&C===right)ans.push([right,V.size]);break;}V.add(k);[L,C]=succ(L,C);}
 }
 return {p,ans};
}

const {pow,same}=trans(6);
if(!same(pow(0,13),pow(0,17)))throw Error("zero-relation repeat");
for(const [f,L] of [[["1"],10],[["11","1111"],8],[["1011","1101"],10],[["1111"],7],[["1011"],9]]){
 const words=f.flatMap(x=>Array.from({length:33-L},(_,i)=>"0".repeat(L+i)+x));
 const z=sparseFamily(6,words);
 if(z.bad.length)throw Error("nonconstant mask "+f);
 console.log({f,L,components:z.groups});
}
for(const [z,u] of [[6,"11"],[7,"1011"]]){
 const f=sparseFamily(6,["0".repeat(z)+u]);
 if(f.bad.length)throw Error("special exclusion");
}
const tori=[1,2,3,4].map(g=>spatial(g));
if(JSON.stringify(tori)!==JSON.stringify([{p:4,ans:[[3,7]]},{p:6,ans:[[11,84]]},{p:8,ans:[]},{p:10,ans:[[139,155]]}]))throw Error("torus census");
console.log(tori);
~~~

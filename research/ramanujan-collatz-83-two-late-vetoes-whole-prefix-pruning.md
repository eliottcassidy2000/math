# Whole-prefix quarantine for the two length-83 landing-4 tapes

The fixed (32,32) square pair survives. This sharpens the *timing of the two final vetoes*, not the global horizon. [The width-83 proof](https://github.com/eliottcassidy2000/math/blob/8b5e43dd0ca7ce2b49c961506814727a0d66f2ff/research/heraclitus_collatz_third_square_join_exclusion_83_whole_initial_ascent.md) identified two terminal tapes. [The truncated ternary carry](https://github.com/eliottcassidy2000/math/blob/21fce16f09235e49cf9843fd1248a50dae4cd3a2/research/collatz-83-late-veto-truncated-ternary-carry-compiler.md) and [short-register calculation](https://github.com/eliottcassidy2000/math/blob/c4fa0c28cc525d8c046879a11ca268a0c50b93a6/research/hardy-collatz-83-late-vetoes-short-ternary-registers.md) move their phase decoding before the full leaf test. They do not make a prefix fail until all its continuations fail.

**Exact prefix bounds for this bank.** On the two named branches, both late primes plus the archived 20-bit dyadic suffix screen exclude every width-83 extension after prefixes of lengths **80 and 79**, respectively, without fixing the final odd count. The immediately shorter prefixes each have exactly one formal survivor: 53 odd inverses with the appended suffix `0000` or `01011`, respectively. These are survivors of the bank, not integer witnesses. If the target odd count is independently fixed at 54, both cutoffs improve to **78**; each length-77 prefix admits one bank survivor (appended `001011` or `101011`). With only its corresponding late prime and final odd count fixed at 54, each branch can be dropped at 80, not 79 (three of four continuations pass at 79).

## Why it is safe

At inverse depth l and odd count h, maintain signed numerator offset c by c -> 2c or 2c-3^h. Integrality imposes 27*2^l B +16c = 0 mod 3^h, where B=(8*3^20*b^2+92064214136)/14755320499 and b is the second Pell coordinate. At h=27 or 31 this determines b^2 mod 81 or 6561. All extensions retain the mark because their earlier inverse vertices are the same. On the first and second tapes those registers fill at l=(46,52) and (47,53), respectively. This pins two possible b^2 residues at each late prime per tape. These are projected sets: choosing a different phase at each prime is a *relaxation* and cannot cause a false veto.

For every attainable final odd count H, fix it in the terminal test and compute reachable suffix residues by both inverse transitions. A continued word must reach one of the accepted residues at **both** primes and the 20-bit dyadic screen, using the *same suffix*. The true dyadic square residue is represented by (c-7*3^H)/3^H, or by that value plus 27*2^17 on rung 7. Restrict H>=53 by the original height slope. This is the inverse-word version of not branching twice on one shared variable, as in the [Gilbreath shared middle](https://github.com/eliottcassidy2000/math/blob/07ba33e1b2af1650cec32e71e68ee2816303a5d8/research/fermat-gilbreath-shared-middle-parity-box-ceiling-replay.md); compare the affine itinerary bookkeeping in [Tao, §2](https://arxiv.org/pdf/1909.03562#page=14). It is not a transfer of Tao's density theorem or a bound for other prefix families.

Implementation for larger scans: at a fixed prefix phase key and final H, mark the bad terminal states and propagate universal badness backward: a state is bad exactly when all admissible edges land at a bad state at the next depth. Keep a joint residue state, or use intersection of the *suffix-word masks* for each probe. Do not intersect separate yes/no claims that a suffix exists. For four or five remaining positions, direct replay is cheaper than constructing a full product table.

## Replay (JavaScript)

```js

const gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=(x,m)=>Number((x%BigInt(m)+BigInt(m))%BigInt(m));
const E=[4920977179,13043710528,5666050279,12298637428],S=[23573,64920,89109,130456];
const P=14755320499n,J=3n**20n,K=92064214136n;
const assert=(x)=>{if(!x)throw Error('check')};
const step=([a,b],m)=>[(5*a+12*b)%m,(2*a+5*b)%m];
function mk(p,d,k){
 const q=3**k, g=2*3**(k-1);assert(gcd(d,2*3**31)===g);
 let u=[1,1], v=[1,1];const ph=new Map(), raw=[];
 for(let e=0;e<g;e++){
  if(e%3===1) {const x=u[1]**2%q; if(!ph.has(x))ph.set(x,new Set()); ph.get(x).add(e);}
  u=step(u,q);
 }
 assert(u.join()==="1,1");
 for(let e=0;e<d;e++){
  if(E.some(t=>t%gcd(d,Number(P-1n))===e%gcd(d,Number(P-1n))&&S.some(z=>z%gcd(d,131072)===e%gcd(d,131072)&&t%2===z%2)))raw.push([e,v[1]**2%p]);
  v=step(v,p);if(v.join()==="1,1")assert(e+1===d);
 }
 assert(v.join()==="1,1");
 const sq=new Uint8Array(p);for(let a=0;a<p;a++)sq[a*a%p]=1;
 return {p,d,k,q,g,raw,ph,sq};
}
const bank=[mk(82241,82242,4),mk(139969,34992,8)];
function prefix(t,H){
 let l=1,h=0,c=-14n;
 for(const b of t.slice(1)){l++; c*=2n;if(b==="1")c-=3n**BigInt(h++);
  if(h===H)break;}
 return [l,c];
}
function pow(a,n,m){let b=1n;for(;n;n>>=1n,a=a*a%m)if(n&1n)b=b*a%m;return b;}
function compile(a,t,x,L=83,H=54){
 const {p,k,q,g,raw,ph,sq}=a;
 const [hit,c]=prefix(t,23+k), M=BigInt(q);
 // c need not itself be divisible by 3^23: cancel only after putting terms together.
 const numerator=-16n*c*P-27n*2n**BigInt(hit)*K;
 assert(numerator%3n**23n===0n);
 const x0=mod((numerator/3n**23n)*pow(8n*2n**BigInt(hit),2n*M/3n-1n,M),q);
 assert(x0===mod(x,q));
 const y=[...new Set(raw.filter(([e])=>ph.get(x0).has(e%g)).map(([,v])=>v))];
 const F=16n*3n**BigInt(H)*P,A=27n*(2n**BigInt(L)+3n**BigInt(H));
 const coeff=mod(F*16n*P,p),off=y.map(v=>mod(F*(A*(8n*J*BigInt(v)+K)-112n*P*3n**BigInt(H)),p));
 return {hit,x0,y,coeff,off,p,sq};
}

const t = ["00111000111111100001101101101101101011110001011100111011011111111111111011001111000","00111010111111000000100011010110111010111101011101011111111111110101101101011010111"];
const M=2**20,S2=new Uint8Array(M);
for(let a=0;a<M/2;a++) S2[a*a%M]=1;
function survivors(i,l,fixed) {
  const tape=t[i], x=[170884336048798n,182546676450940n][i];
  let c0=-14n,h0=0;
  for(const bit of tape.slice(1,l)){c0*=2n;if(bit==="1")c0-=3n**BigInt(h0++);}
  const out=[];
  for(let H=Math.max(53,h0);H<=h0+83-l;H++){
    if(fixed && H!==54)continue;
    const r=bank.map(a=>compile(a,tape,x,83,H));
    assert(r.every(u=>u.hit<=l));
    const B=3n**BigInt(H), inv=pow(B,BigInt(M/2-1),BigInt(M));
    function walk(j,h,c,w){
      if(H-h>83-j||h>H)return;
      if(j===83){
        const v=mod((c-7n*B)*inv,M);
        if(!S2[v]&&!S2[(v+27*2**17)%M])return;
        if(r.every(u=>u.off.some(o=>u.sq[(o+u.coeff*mod(c,u.p))%u.p])))out.push([H,w]);
        return;
      }
      walk(j+1,h,2n*c,w+"0");
      if(h<H)walk(j+1,h+1,2n*c-3n**BigInt(h),w+"1");
    }
    walk(l,h0,c0,"");
  }
  return out;
}
for(let i=0;i<2;i++){
  for(let l=77;l<=80;l++) console.log(i,l,survivors(i,l,false),survivors(i,l,true));
  assert(survivors(i,78,true).length===0 && survivors(i,77,true).length===1);
  const stop=[80,79][i];
  assert(survivors(i,stop,false).length===0 && survivors(i,stop-1,false).length===1);
}

```

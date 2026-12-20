# All-depth even-run ceilings at half-gap caps three and four

The [depth-two through four parity wheel](https://github.com/eliottcassidy2000/math/blob/cbdd9a173f9125dd2e8404da33e6a359dd41e2c1/research/erdos-gilbreath-deep-even-runs-sharp-small-cap-wheel.md) extends to every depth at these two caps. Depth zero below means the raw half-gap row. Including zeros, the exact admissible maxima in successively indexed depths are:
```
cap 3: 1,6,5,4,6,5,7,6,7,6,6,5,4,4,3,2,2,1
cap 4: 5,6,10,9,9,8,7,8,13,12,11,10,11,10,9,9,11,10,12,11,10,10,10,9,11,10,9,8,8,9,8,7,6,5,4,3,3,2,1,1
```
Beyond the displayed depths even a single output cell would require more raw sites than any wheel component. These are unconditional ceilings for actual consecutive primes starting above 41, not claims that the admissible maxima occur on primes.

The deeper runs above are **entirely zero**: at either cap every positive even entry is ruled out at depth four and higher. Keeping positive even entries only gives depth-zero through depth-three maxima 1,2,1,4 at cap 3 and 5,4,1,4 at cap 4. For the cap-4 prime scan through 10⁷, starting above 41, the actual even-run maxima (including zeros) are 5,6,7,6,5,6,5,6,5,4,3,3,2,1,1; beyond depth 14 none occurred in the scan. In particular the admissible cap-4 depth-eight maximum 13 is not the observed maximum 5.

## Exact wheel and diagonal replay
For odd primes p≤19, the raw half-gap offsets x of a prime run beginning at n must avoid x≡−n/2 mod p; CRT translates those forbidden residues to zero simultaneously. In normalized sites the successive gaps are the half-gaps, at most the cap. A wheel gap above cap cannot be crossed, even when skipping sites. The longest wheel components contain 19 sites at cap 3 and 41 at cap 4. Retain each component up to translation and enumerate every increasing path of step at most cap. For 23≤p≤41 reject any prefix covering all residues. A valid shorter segment after a rejected prefix is not lost because the search starts at every site independently. Any prime >41 is unable to cover all residues with at most 41 sites, so the surviving witnesses are all-prime admissible (parity of the original prime labels is automatic). The enumerations visit 142,303 and 7,665,997 prefixes, respectively.

After appending the half-gap x, set the new right diagonal to R_0=x and R_d=|R_(d−1)−old_(d−1)|. For any fixed d this gives the actual absolute-difference output, not just a mod-2 relaxation, and updates its current run. As a cross-check, a separate parity-only implementation reproduced the same including-zero vector via prefix XOR. For example, an all-zero depth-eight run of length 13 uses normalized prime offsets
```
0,1,3,4,6,9,10,13,15,16,18,21,25,28,31,34,36,39,43,46,48,49
```
(double these to get full offsets). The prime census is separate and uses no assumption of attainment.

```js
const P=[3,5,7,11,13,17,19],W=P.reduce((a,b)=>a*b,1),bad=new Uint8Array(W);for(const p of P)for(let i=0;i<W;i+=p)bad[i]=1;
function components(cap){let p=-1,cut=-1;for(let i=0;i<W;i++)if(!bad[i]){if(p>=0&&i-p>cap){cut=i;break;}p=i;}if(cut<0)throw Error("no cut");let out=new Map(),a=[],v=-Infinity;function take(){if(!a.length)return;let b=a.map(x=>x-a[0]);out.set(b.join(),b);}for(let t=0;t<W;t++){let i=cut+t;if(bad[i%W])continue;if(i-v>cap){take();a=[];}a.push(i);v=i;}take();return [...out.values()];}
function solve(cap, positive) {
 const C=components(cap),depthMax=Math.max(...C.map(a=>a.length))-2,best=Array(depthMax+1).fill(0),witness=[], primes=[23,29,31,37,41];let calls=0;
 const masks=primes.map(p=>(1n<<BigInt(p))-1n),shifts=[1n,2n,4n,8n,16n,32n]; 
 for(const a of C) {
  const allowed=a.map((x,i)=>{let j=i+1;while(j<a.length&&a[j]-x<=cap)j++;return j;});
  let path=[], live=Array.from({length:a.length+1},()=>new Uint8Array(depthMax+1));
  const layers=Array.from({length:a.length+1},()=>new Uint8Array(depthMax+2));function go(pos){
   const L=path.length;calls++;
   if (L>=23&&primes.some((p,k)=>{if(L<p)return false;let m=0n;for(const x of path)m|=1n<<BigInt(x%p);return m===masks[k];}))return;
   for(let d=0;d<=Math.min(L-2,depthMax);d++){const run=((positive&&!layers[L][d])||(layers[L][d]&1))?0:1+live[L-1][d];live[L][d]=run;if(run>best[d]){best[d]=run;const cut=L-(run+d+1);witness[d]=path.slice(cut).map(x=>x-path[cut]);}}
   for(let j=pos+1;j<allowed[pos];j++){const v=layers[L+1],w=layers[L];v[0]=a[j]-a[pos];for(let d=1;d<L;d++)v[d]=Math.abs(v[d-1]-w[d-1]);path.push(a[j]);go(j);path.pop();}
  }
  for(let i=0;i<a.length;i++){path=[a[i]];go(i);}
 }
 return {cap,best,witness,calls};
}
function actual(X,cap){const S=new Uint8Array(X+1),best=[],windows=[];for(let i=2;i*i<=X;i++)if(!S[i])for(let j=i*i;j<=X;j+=i)S[j]=1;
let a=[],q=0;
function take(){let v=a.slice(1).map((a1,j)=>(a1-a[j])/2);for(let d=0;v.length;d++,v=v.slice(1).map((x,j)=>Math.abs(x-v[j]))){let l=0;for(let i=0;i<v.length;i++){l=(v[i]&1)?0:l+1;if(l>(best[d]??0)){best[d]=l;windows[d]=[a[i-l+1],a[i+d+1]];}}}}
for(let i=43;i<=X;i+=2)if(!S[i]){if(i-q>2*cap){take();a=[];}a.push(i);q=i;}take();return {best,windows};}
for (const cap of [3,4]) {
  console.log(solve(cap,false).best,solve(cap,true).best);
}
console.log(actual(10000000,4));
```

The [positive-only mod-three rail](https://github.com/eliottcassidy2000/abstract-structures/blob/26d5cb9c8d00ae99f14fefa086e079f09f9086c6/abstract-concepts/gilbreath-positive-depth-two-mod-three-wheel.md), [common residue of first differences](https://github.com/eliottcassidy2000/math/blob/876ec3a1edd7ce10b5995558afa008756169c903/research/hardy-gilbreath-depth-two-divisible-run-last-gap-wheel.md), and [first-hit cones](https://github.com/eliottcassidy2000/math/commit/0feb088178100a566766539ab948341f1fdef536) distinguish literal zeros, a parity read, and the correct boundary state. This does not establish the leading-one conjecture.

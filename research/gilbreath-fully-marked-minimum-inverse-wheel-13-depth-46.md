# Both endpoints plus prime 13 give a sharp depth-46 inverse wheel

Extend the [top-signed inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/a97dd6b67db8626db6586d033a042a38e07fe49a/abstract-concepts/gilbreath-minimum-fragmentation-signed-inverse-prime-wheel.md) of the lightest maximally fragmented driver. Lower inverse rows still always subtract. The first half-gap is h_0=2^d+1 and later half-gaps, going right-to-left, are h_(k+1)=h_k ± 2^(d−k−1). There are d+1 increasing odd labels.

**Include both endpoints of the first gap.** If x is the left label at gap h_0, the other label is x+2h_0. The prior clock starting at x with any unit residue describes a one-open-end scan: the subsequent transitions use h_1 onward. To test the whole tape, restrict the initial states to those with both x and x+2h_0 units.

**Remove the clock from the transition.** At a step of exponent e, divide both coordinates by 2^e in the odd wheel, writing X=x/2^e, H=h/2^e. From exponent e to e−1 the map is
```
H' = 2(H ± 1)
X' = 2X − 2H'
```
so the only depth dependence is the initial H=2+2^(1−d). Keep unit X' and initial units X,X+2H. There are only 60 initial phases modulo 3·5·7·11·13. With both endpoints marked, the wheel through 11 has exactly seven infinite phases: 0,1,47,51,52,57,58 mod 60. Prime 13 kills all 60 phases in at most 50 steps. Evaluating the required d−1 steps gives last wholly unit-admissible depth 46. It has a single surviving signed word and phase modulo the 13-wheel.

At depth 46 the word below has 47 actual distinct offsets on the unscaled tape. Each prime up to 47 misses a residue; larger primes are automatic by cardinality. Therefore depth 46 is sharp for **full admissibility of the translation family**. This is not an actual prime tuple or a consecutive-prime realization. Dickson's conjecture would yield simultaneous primes with skips.

The same upper cutoff holds for any actual prime-labelled tape of this restricted form, including small prime exceptions. The smallest possible half-gap at any position is 3. At most two labels can lie among the odd primes ≤13, since any three labels would span at least 12. The other labels form a suffix. Run the marked wheel on the rightmost d−1 labels, i.e. check the right endpoint and run d−3 transitions from x. The same table excludes every d≥47, so allowing up to two small primes on the far left cannot rescue a forbidden depth. This is still only the top-signed family.

## Replay

```js
function solve(M, dph, P, blocks=5){
  let unit=new Uint8Array(M); const gcd=(a,b)=>b?gcd(b,a%b):a;
  for(let a=0;a<M;a++)if(gcd(a,M)==1)unit[a]=1;
  const list=[];for(let x=0;x<M;x++)if(unit[x])list.push(x);
  let pow=[1];for(let i=1;i<=P;i++)pow.push(pow.at(-1)*2%M);
  const ans=[];
  for(let d of dph){
    let H=(2+pow[(1-d+P)%P])%M;let A=new Set(list.filter(x=>unit[(x+2*H)%M]).map(x=>x*M+H)), ended=0, sizes=[A.size];
    let past=new Map();
    for(let s=1;s<=P*blocks;s++){
      let B=new Set();for(let v of A){
       let h=v%M,x=(v-h)/M,t=h===0?2*(M-1):2*(h-1),u=h+1===M?0:2*(h+1);
       if(t>=M)t-=M;if(u>=M)u-=M;
       let y=(2*x-2*t+2*M)%M,z=(2*x-2*u+2*M)%M;
       if(unit[y])B.add(y*M+t);if(unit[z])B.add(z*M+u);
      }
      A=B;if(!A.size){ended=s;break;}
      if(s%P===0){sizes.push(A.size);let key=[...A].sort((a,b)=>a-b).join(",");if(past.has(key)){ended=-s;break;}past.set(key,s);}
    }
    ans.push([d,ended,sizes]); 
  }return ans;
}
function witnesses(d,M){
 const gcd=(a,b)=>b?gcd(b,a%b):a, unit=Array.from({length:M},(_,x)=>gcd(x,M)===1);
 let ps=[1];for(let k=1;k<=d;k++)ps.push(2*ps[k-1]%M);
 let R=[];for(let x=0;x<M;x++)if(unit[x])R.push([x,(ps[d]+1)%M,"",x]);
 for(let k=d-1;k>=1;k--){let S=[];for(let [x,h,w,i] of R)for(let s of [-1,1]){let u=(h+s*ps[k]+M)%M,y=(x-2*u+2*M)%M;if(unit[y])S.push([y,u,w+(s===1?"1":"0"),i]);}R=S;}
 return R;
}
function offsets(d,w){let h=(1n<<BigInt(d))+1n,L=[0n],x=0n;for(let i=0;i<w.length;i++){h+=BigInt(w[i]==="1"?1:-1)*(1n<<BigInt(d-1-i));x-=2n*h;L.push(x)}return L;}
function bad(d,w,seq){let L=offsets(d,w);return seq.filter(p=>new Set(L.map(x=>(x%BigInt(p)+BigInt(p))%BigInt(p))).size===p)}
const all=solve(15015,Array.from({length:60},(_,i)=>i),60);
if(all.some(z=>z[1]<=0)||Math.max(...all.map(z=>z[1]))!==50)throw Error("phase exhaustion");
for(let d=47;d<60;d++)if(d-3<all[d][1])throw Error("small-prime prefix");
const om=solve(1155,Array.from({length:60},(_,i)=>i),60,15);
if(om.filter(z=>z[1]<0).map(z=>z[0]).join()!=="0,1,47,51,52,57,58")throw Error("11-wheel");
const W="101001011010010101001010101010101011110100000",d=46;
const mod=15015,gcd=(a,b)=>b?gcd(b,a%b):a;
const R=witnesses(d,mod).filter(z=>gcd(Number((BigInt(z[3])+2n*((1n<<46n)+1n))%15015n),mod)===1);
if(R.length!==1||R[0][2]!==W||R[0][3]!==9622)throw Error("witness");
const V=offsets(d,W);V.push(2n*((1n<<46n)+1n));
const pp=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47];
const missing=pp.map(p=>Array.from({length:p},(_,a)=>a).find(a=>V.every(z=>(z+BigInt(a))%BigInt(p)!==0n)));
if(missing.join()!=="1,1,2,4,8,2,11,7,1,5,3,2,2,1,3")throw Error("all-prime admissibility");
```

The boundary distinction is the same as a marked tournament edge versus deletion of its endpoint. Rescaling the state is an exact finite-clock quotient, not a truncation of the driver; adding the missing endpoint restores the actual pair test rather than strengthening the tuple definition.

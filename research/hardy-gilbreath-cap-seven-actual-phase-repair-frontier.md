# How many residues must change to guard the actual cap-seven shape?

The nine-transition cap-seven run at \(n=591027781433\) has word `765154515673`. For each prime cutoff \(P\), start with the actual residues of \(n\) at all primes through \(P\). Hold the 13 marked positions free of divisibility and ask how many prime residues must be changed before all 43 omitted odd positions have a divisibility guard. Changed residues must still avoid all marks. CRT makes each repaired vector a progression. This is a distance from the actual start's vector, not the number of primes in the guard or a primality claim about the progression.

| First cutoff | Minimum changes until next cutoff |
|---:|---:|
| below 37 | impossible |
| 37 | 6 |
| 41 | 5 |
| 47 | 4 |
| 67 | 3 |
| 829 | 2 |
| 34,319 | 1 |
| 334,177 | 0 |

The initial six independently matches [Lagrange’s distance at 37](https://github.com/eliottcassidy2000/math/blob/ea37c4e0f2cbc60fce9152ef7d122ea98695e273/research/lagrange-cap-seven-guard-phase-exchange-geometry.md). At 829 change only the residues at 11 and 19, to 5 and 18. At 34,319 changing only \(n\bmod 11\) to 5 covers the final stubborn site \(+6\). Zero changes agrees with [Euler’s actual-divisor ledger](https://github.com/eliottcassidy2000/math/blob/0acf86a2e8e40e1b9993602812b4eea08330e7f6/research/euler-gilbreath-cap-seven-actual-guard-vs-phase.md). [Neményi’s shape cutoff](https://github.com/eliottcassidy2000/math/blob/3feae4688be214d1690e5ca62de678b0bd87ce4d/research/nemenyi-gilbreath-cap-seven-nine-residue-guard-frontier.md) and [Gauss’s modulus minimum](https://github.com/eliottcassidy2000/math/blob/2b0304315096325766ec2a9d51d7e08b52e53fd5/research/gauss-gilbreath-cap-seven-minimum-guard-modulus.md) optimize different quantities.

## Exact finite reduction

Through 113 an OR-mask dynamic program charges 0 for the original residue and 1 for every alternative. The phases at 2, 3 and 5 are forced and leave 17 omitted sites to track. For larger cutoffs we only need the small-prime cost table through 53. Indeed distinct even offsets within span 110 cannot agree modulo any odd prime at least 59: equality would require an offset difference of at least twice that prime. Every such prime can therefore cover a single chosen hole without striking any mark.

At each large cutoff let \(F\) be the holes already covered by the actual residues at primes at least 59 and within the cutoff. If the low-prime choices cover \(S\), then each hole outside \(S\cup F\) needs its own high-prime edit. This is a lower bound even if changed high primes lose previous coverage. For the matching upper bound there are already eleven fresh primes in [59,113] whose original residues hit none of the 17 tracked holes. The minimizing expression \(\operatorname{cost}(S)+|H\setminus(S\cup F)|\) is at most three at 113 and cannot increase later, so assigning one *fresh* prime to each uncovered hole always works and loses nothing. It suffices to evaluate at 113 and the distinct prime-factor events of the 17 actual hole values. The large primes between those events create no new free coverage and cannot lower an already attained lower bound.

## Standalone replay (JavaScript)

```js
const text=console.log;

const Z=[0];for(const d of "765154515673")Z.push(Z.at(-1)+2*Number(d));
const H=Array.from({length:54},(_,i)=>2*i+2).filter(x=>!Z.includes(x)&&((x+2)%3)&&((x+3)%5));
const ref=591027781433,N=1<<H.length, mask=N-1;
const P=[];for(let p=3;p<=113;p+=2)if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
const get=(p,r)=>H.reduce((m,x,i)=>m|((x+r)%p===0?1<<i:0),0);
const D=P.filter(p=>p>5).map(p=>[p,Array.from({length:p},(_,r)=>r).filter(r=>Z.every(x=>(x+r)%p)).map(r=>[r,get(p,r)])]);
let full=new Uint8Array(N).fill(255);full[0]=0;
let low,last=255;const lowLayers=[full],lowD=[];
for(const [p,row] of D){
 const t=new Uint8Array(N).fill(255), base=ref%p;
 for(let i=0;i<N;i++)if(full[i]<255)for(const [r,h]of row){const j=i|h,d=full[i]+(r!==base);if(d<t[j])t[j]=d;}
 full=t;if(p<=53){lowLayers.push(t);lowD.push([p,row]);}if(p===53)low=full.slice();
 if(full[mask]!==last){last=full[mask];text([p,last]);}
}
function factor(n){const f=[];for(let d=2;d*d<=n;d++)if(n%d===0){f.push(d);do{n/=d;}while(n%d===0);}if(n>1)f.push(n);return f;}
const primes=[...new Set(H.flatMap(x=>factor(ref+x)).filter(p=>p>=59))].sort((a,b)=>a-b);
let free=0;
function pop(x){let z=0;while(x){x&=x-1;z++;}return z;}
const fresh=P.filter(p=>p>=59&&!get(p,ref%p));if(fresh.length<3)throw Error("fresh shortage");
function rangeMin(free){
 let ans=255;
 for(let m=0;m<N;m++)if(low[m]<255)ans=Math.min(ans,low[m]+pop(mask&~(m|free)));
 if(ans>fresh.length)throw Error("not enough fresh");
 return ans;
}
for(const q of [...new Set([113,...primes.filter(p=>p>113)])]){
 free=primes.filter(p=>p<=q).reduce((m,p)=>m|get(p,ref%p),0);
 const v=rangeMin(free);
 if(v!==last){last=v;text([q,v,H.filter((_,i)=>!(free>>i&1))]);}
 if([829,34319].includes(q)){
   let m=low.findIndex((v,m)=>v+pop(mask&~(m|free))===last);
   const needed=H.filter((_,i)=>((mask&~(m|free))>>i)&1), changes=[];
   for(let i=lowD.length-1;i>=0;i--){
     const [p,R]=lowD[i],a=lowLayers[i],b=lowLayers[i+1];let ok=false;
     for(let x=0;x<N&&!ok;x++)if(a[x]<255)for(const [r,z]of R)if((x|z)===m && a[x]+(r!==ref%p)===b[m]){
       if(r!==ref%p)changes.push([p,r]);m=x;ok=true;break;
     }if(!ok)throw Error("backtrack");
   }
   needed.forEach((h,i)=>changes.push([fresh[i],(fresh[i]-h%fresh[i])%fresh[i]]));
   text([q,needed,changes,fresh]);
 }
}

```

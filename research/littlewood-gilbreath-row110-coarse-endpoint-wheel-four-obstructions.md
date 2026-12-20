# Endpoint sums and the small wheel still allow a false row-110 seed

The [coarse period-four seams](https://github.com/eliottcassidy2000/math/blob/cb285fdf33788c06998619f77ab7aa494c9b0ec2/research/fermat-gilbreath-period-four-coarse-endpoint-certified-seams.md) can be recovered by endpoint length and a few prime tests. The rooted row-110 seed has a concrete obstruction beyond that local seam test. On the first 262,144 half-gaps through 3,681,151, preserve the usual four-wide bands, parity, the first and last prime, and the endpoint of **every unmodified portion** of the tape. A two-site edit at raw indices 149,678 and 149,680 changes the local word

    (18,3,7) -> (16,3,9),

anchored at the unchanged primes 2,010,611 and 2,010,667. The two intermediate marks move from 2,010,647 and 2,010,653 to 2,010,643 and 2,010,649. Both pass every prime test through 47. Yet row-110 cell **149,577** changes from 0 to 2: the odd lane is no longer binary. This isn't an actual-prime counterexample: the two new marks factor as 1,409·1,427 and 71·28,319. It shows a genuine false completion, not merely that a box envelope failed to prove binary cooling.

## Exact radius-12 two-edit census

Restrict to two raw sites after the initial 111 entries at distance at most 12. Switch each to its other member in the measured parity band, with opposite changes so that the total span is fixed. Test the shifted intermediate sites at all primes through 47. There are **13,943** surviving placements; **four** change the seed row and each breaks its odd binary lane or cap 2. Their first bad seed sites and minimum blocking primes are:

| Changed raw sites | First failing seed site | Height change there | Smallest blocking prime |
|---|---:|---:|---:|
| 149678,149680 | 149577 | 0→2 | 71 |
| 149685,149687 | 149625 | 1→3 | 67 |
| 202315,202317 | 202235 | 0→2 | 761 |
| 224658,224659 | 224611 | 1→5 | 1223 |

The four rejection lists are respectively {71,1409,1427,28319}, {67,317,6343,30011}, {761,1237,2251,3659}, {1223,2549}. They are pairwise disjoint, so four new prime tests are necessary to block these four completions. The panel **{67,71,761,1223}** attains four and minimizes its largest test prime. This is sharp only for the named two-edit family, not for arbitrary allowed changes to a coarse tape.

## Replay

The sparse verifier propagates the altered patch only while it differs from the reference; only shifted interior prime positions need testing. The arithmetic factors of the four blocking lists are independently recovered by trial division.

```js
function pair(N,d,maxK){
 const sie=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),ps=[];
 for(let p=2;p<sie.length&&ps.length<N+2;p++)if(!sie[p]){ps.push(p);for(let k=p*p;k<sie.length;k+=p)sie[k]=1;}
 const R=[Uint8Array.from({length:N},(_,i)=>(ps[i+2]-ps[i+1])/2)];
 for(let t=1;t<=d;t++){const old=R[t-1],row=Uint8Array.from({length:old.length-1},(_,i)=>Math.abs(old[i+1]-old[i]));R.push(row);}

 const V=new Uint8Array(d+maxK+4),W=new Uint8Array(d+maxK+4);
 let eligible=0,live=0,bad=0,result=null,first=null,records=[];
 const delta=g=>g<=2?0:((Math.floor((g-3)/2)&1)?-2:2);
 for(let j=d+1;j<N;j++){
  const delta0=delta(R[0][j]);if(!delta0)continue;
  let legal=true;
  for(let s=1;s<=maxK&&j+s<N;s++){
   {const x=ps[j+s+1]+2*delta0;if([3,5,7,11,13,17,19,23,29,31,37,41,43,47].some(p=>x%p===0&&x!==p))legal=false;}
   if(!legal)break;
   if(delta(R[0][j+s])!==-delta0)continue;
   eligible++;let from=j,to=j+s,gone=false;
   V.set(R[0].subarray(from,to+1),0);V[0]+=delta0;V[s]-=delta0;
   for(let t=0;t<d;t++){
    const l=from-1,r=Math.min(to,N-t-2),A=R[t],B=R[t+1];let f=r+1,h=l-1;
    for(let k=l;k<=r;k++){const x=k===from-1?A[k]:V[k-from],y=k===to?A[k+1]:V[k+1-from],v=Math.abs(x-y);W[k-l]=v;if(v!==B[k]){if(f===r+1)f=k;h=k;}}
    if(h<f){gone=true;break;}
    V.set(W.subarray(f-l,h-l+1),0);from=f;to=h;
   }
   if(gone)continue;live++;
   const report=(i)=>({j,s,delta0,i,old:R[d][i],value:V[i-from],gaps:[...R[0].subarray(j,j+s+1)],p:ps.slice(j+1,j+s+3),cone:ps.slice(i+1,i+d+3)});
   for(let i=from;i<=to;i++)if(V[i-from]!==R[d][i]){first??=report(i);if(V[i-from]>((i&1)?1:2)){result??=report(i);records.push(report(i));bad++;break;}}
  }
 }
 return {N,d,eligible,live,bad,first,result,records};
}
const a=pair(262144,110,12);
if(a.eligible!==13943||a.live!==4||a.bad!==4)throw Error('census');
function factors(n){let s=[];for(let p=2;p*p<=n;p++)if(n%p===0){s.push(p);while(n%p===0)n/=p;}if(n>1)s.push(n);return s}
const B=a.records.map(x=>[...new Set(x.p.slice(1,-1).flatMap(y=>factors(y+2*x.delta0)))].sort((a,b)=>a-b));
if(JSON.stringify(B)!=='[[71,1409,1427,28319],[67,317,6343,30011],[761,1237,2251,3659],[1223,2549]]')throw Error(B);
```

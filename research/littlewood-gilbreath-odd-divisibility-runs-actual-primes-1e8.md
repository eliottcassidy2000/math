# Odd-prime divisibility with and without zero runs, on actual primes through 10^8

I folded the half-gap tape of all 5,761,454 consecutive odd primes through one hundred million using **integer absolute differences**, not modular signed differences. For each depth below and each odd prime q I separately counted divisible runs allowed to be all zero, and divisible runs required to have at least one positive multiple of q.

| Depth | Maximum integer height | Longest zero run | Longest odd-prime divisible run with a positive entry | Prime labels at that maximum |
|---:|---:|---:|---:|:---|
| 39 | 59 | 24 | 15 | 3, 5 |
| 63 | 52 | 19 | 16 | 3, 19 |
| 127 | 21 | 23 | 9 | 5 |
| 173 | 2 | 20 | 0 | none |
| 174 | 1 | 19 | 0 | none |

At all five depths the unrestricted divisible-run maximum for **every** odd prime equals the zero maximum. Yet the positive-entry restriction distinguishes the odd primes: at depth 127 the best mod-3 run is seven cells, versus nine mod 5. The mod-3 witness is entirely positive: (18,12,12,12,12,15,15) on support from 37,304,513 to 37,306,991. The mod-5 record is (0,0,0,0,0,0,0,5,5). More surprisingly, at depth 63 the mod-19 record has fifteen consecutive 38s followed by one zero. That ties the best genuine mod-3 length there. Trial division and local integer folding reproduce these words.

This complements the [binary retirement ledger](https://github.com/eliottcassidy2000/math/blob/927e1eaefcb3ae7a0cd68f665a407cdd6f7c4fcb/research/gilbreath-actual-prime-retirement-through174-and-pascal-lifetime.md): depth 173 still has height two, but for odd divisibility already looks binary in the sense that only zeros count. It also separates parity from divisibility in the [dyadic lag census](https://github.com/eliottcassidy2000/math/blob/51af190cd81ffcb62a7d0910f55c461e1a6440d9/research/littlewood-gilbreath-dyadic-actual-prime-parity-run-census-1e9.md).

A deterministic readout useful here: a length-L divisible run at positive depth d is equivalent to a length-(L+1) constant mod-q run one row earlier, since q divides |a−b| exactly when a≡b. It contains a positive entry exactly when that parent run is not literally constant as a word over the integers. This identity does not allow one to reduce all the intermediate absolute values modulo q. No extra q beyond the computed row height can change the result because it divides no positive cell.

## Replay

```js
const run=N=>{
 const S=new Uint8Array((N>>1)+1);for(let p=3;p*p<=N;p+=2)if(!S[p>>1])for(let j=p*p>>1;j<=N>>1;j+=p)S[j]=1;
 let n=0;for(let p=3;p<=N;p+=2)if(!S[p>>1])n++;
 const P=new Uint32Array(n),A=new Uint16Array(n-1);let k=0;
 for(let p=3;p<=N;p+=2)if(!S[p>>1]){if(k){const h=(p-P[k-1])/2;if(h>=65536)throw Error("overflow");A[k-1]=h;}P[k++]=p;}
 const out={};
 for(let d=0,L=n-1;d<=174;d++,L--){
  if([39,63,127,173,174].includes(d)){
   let H=0;for(let i=0;i<L;i++)H=Math.max(H,A[i]);
   const Q=[0,2,3];for(let j=5;j<=H;j+=2)if(Q.slice(1).every(p=>j%p))Q.push(j);
   const rows=[];
   for(const q of Q){let best=0,nzBest=0,w,wnz,count=0,nzCount=0,l=0,t=0;
    for(let i=0;i<=L;i++){
     const val=i<L?A[i]:-1;
     if(val>=0&&(q?val%q===0:val===0)){l++;if(val)t++;continue;}
     if(l){
       if(l>=best){if(l>best){best=l;w=[P[i-l],P[i+d],t];count=0;}count++;}
       if(t&&l>=nzBest){if(l>nzBest){nzBest=l;wnz=[P[i-l],P[i+d],t];nzCount=0;}nzCount++;}
     }l=0;t=0;
    }rows.push({q,best,count,w,nzBest,nzCount,wnz});
   }out[d]={H,L,rows};
  }
  if(d<174)for(let i=0;i<L-1;i++){const t=A[i]-A[i+1];A[i]=t<0?-t:t;}
 }
 return {N,n,out};
};
const x=run(10**8);
const got=Object.fromEntries(Object.entries(x.out).map(([d,t])=>[d,t.rows.filter(r=>r.q>=3).map(r=>[r.q,r.best,r.nzBest])]));
if(x.n!==5761454||JSON.stringify(got)!=='{"39":[[3,24,15],[5,24,15],[7,24,13],[11,24,11],[13,24,14],[17,24,9],[19,24,10],[23,24,9],[29,24,9],[31,24,8],[37,24,7],[41,24,4],[43,24,7],[47,24,3],[53,24,7],[59,24,1]],"63":[[3,19,16],[5,19,14],[7,19,12],[11,19,9],[13,19,10],[17,19,9],[19,19,16],[23,19,9],[29,19,6],[31,19,11],[37,19,4],[41,19,5],[43,19,3],[47,19,1]],"127":[[3,23,7],[5,23,9],[7,23,7],[11,23,7],[13,23,3],[17,23,1],[19,23,4]],"173":[[3,20,0]],"174":[[3,19,0]]}')throw Error("divisibility ledger");
for(const {a,b,d,w} of [{"a":20282851,"b":20285281,"d":127,"w":[0,0,0,0,0,0,0,5,5]},{"a":37304513,"b":37306991,"d":127,"w":[18,12,12,12,12,15,15]},{"a":37305391,"b":37306781,"d":63,"w":[38,38,38,38,38,38,38,38,38,38,38,38,38,38,38,0]},{"a":99927001,"b":99927889,"d":39,"w":[15,15,0,0,0,0,0,0,0,0,0,0,0,0,0]}]){
 const P=[];for(let p=a;p<=b;p+=2){let ok=true;for(let q=3;q*q<=p;q+=2)if(p%q===0){ok=false;break;}if(ok)P.push(p);}
 let A=P.slice(1).map((p,i)=>(p-P[i])/2);for(let i=0;i<d;i++)A=A.slice(1).map((t,j)=>Math.abs(t-A[j]));
 if(A.join()!==w.join())throw Error("local witness");
}
console.log(x);
```

This is a finite actual-prime census with no gap cap at the selected depths. It is not a uniform-in-height estimate and does not imply the nonbinary exclusions needed in the [deterministic Gilbreath reduction](https://arxiv.org/html/2607.08712v1#S1.SS4).

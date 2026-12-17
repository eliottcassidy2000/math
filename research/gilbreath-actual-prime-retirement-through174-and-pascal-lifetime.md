# 108 globally missing binary retirement depths through 174

The [exact first-contact ledger through depth 134](https://github.com/eliottcassidy2000/math/blob/8b71db5036e88ab6fb101ad2ecd0bb5002e9f9e2/research/weil-gilbreath-actual-prime-retirement-84-missing-depths.md) extends to 174. Among initial odd-prime half-gap prefixes (starting at 3), **67 first binary depths occur and 108 do not** in 0–174. This excludes the missing depths over all prefixes, not merely over prefixes checked individually. The added attainable depths above 134 are
```
135, 136, 138, 141, 142, 143, 146, 159, 160, 161, 162, 164, 167, 168, 173, 174
```
The sieve to 100,000,000 has 5,761,454 odd primes, ending at 99,999,989. It provides the minima R_d for d=0,…,173; its depth-174 row is binary. R_d is the first right endpoint of a hot (>1) cell. A hot cell has a hot parent, so R_d is nondecreasing. A depth d within the ledger is unattainable iff R_(d−1)=R_d; if the inequality is strict, the prefix ending at R_(d−1) witnesses it. Every first hot packet checked starts after 3, ensuring those witness rows are nonempty. Later primes cannot move any of the observed first contacts earlier.

## A plateau has an exact Pascal lifetime

At the beginning d of a plateau, let H be the hot height at endpoint p=R_d. Every cell strictly to its left is binary. List their terminal suffix from right to left as b_0,b_1,… on depth d. It stays binary under absolute differences, which there equal XOR. After j further folds the neighbor of the marked cell at its preceding depth therefore supplies
```
s_j = XOR_(i bitwise-subset of j) b_i.
```
While the marked height exceeds one it subtracts s_j at each tick. Hence the length of the plateau is the first L for which Σ_(j=0)^(L−1)s_j=H−1, provided the binary prefix remains nonempty that long. This is an equality, not just a bound on parity: it retains the initial height alongside the binary reads. There is no earlier hot endpoint while p remains hot, because all earlier endpoints are already binary. Once p has cooled, it cannot reactivate. The marked suffix length needed for L ticks is just L.

The longest plateau is still 96→110 (right endpoint 1,357,333). A new 13-step plateau 146→159 ties the previous second longest. Their exact cooling words are:
```
 endpoint    jump        height  binary word
  1357333    96 → 110      7     00011010010101
  3826157   112 → 125      7     0101011000101
 17051887   146 → 159      6     0000111000011
```
The [curried Pascal atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) explains the submask stencil; the marked height is what the stencil alone drops. This is a finite-range exact classification for the actual initial prime tape, not an upper bound on all retirement depths or a Gilbreath proof.

## Replay

The fold stops searching to the left of the previous first hot index minus one, because no child further left can have a hot parent. The last checks recover the three cooling words from independently trial-divided consecutive packets.
```js

function ledger(N){
 const S=new Uint8Array((N>>1)+1);
 for(let p=3;p*p<=N;p+=2)if(!S[p>>1])for(let j=p*p;j<=N;j+=2*p)S[j>>1]=1;
 let n=0;for(let i=3;i<=N;i+=2)if(!S[i>>1])n++;
 const P=new Uint32Array(n),A=new Uint16Array(n-1),R=[];let j=0;
 for(let i=3;i<=N;i+=2)if(!S[i>>1]){if(j)A[j-1]=(i-P[j-1])/2;P[j++]=i;}
 let witnessStart=0;
 for(let d=0,l=A.length;d<A.length;d++,l--){
   if(witnessStart)witnessStart--;
   while(witnessStart<l&&A[witnessStart]<2)witnessStart++;
   if(witnessStart===l)break;
   R.push([P[witnessStart],P[witnessStart+d+1],A[witnessStart]]);
   for(let i=0;i<l-1;i++){const t=A[i]-A[i+1];A[i]=t<0?-t:t;}
 }
 return {R,n,last:P.at(-1)};
}

const {R,n,last}=ledger(100000000);
if(n!==5761454||last!==99999989||R.length!==174||R.some(r=>r[0]===3))throw Error("ledger");
const good=[0,...R.flatMap((r,i)=>i&&r[1]>R[i-1][1]?[i]:[]),R.length];
if(good.join()!=="0,1,2,3,4,8,9,10,12,14,15,16,17,18,19,22,23,26,34,38,47,48,49,50,51,56,57,62,63,64,68,72,75,76,79,80,86,91,94,96,110,111,112,125,126,128,129,130,131,132,134,135,136,138,141,142,143,146,159,160,161,162,164,167,168,173,174")throw Error("retirement list");
for(const [p,d,L,H,want] of [[1357333,96,14,7,"00011010010101"],
 [3826157,112,13,7,"0101011000101"],[17051887,146,13,6,"0000111000011"]]){
 const P=[];for(let q=p;P.length<d+L+2;q-=2){let ok=true;
  for(let k=3;k*k<=q;k+=2)if(q%k===0){ok=false;break;}if(ok)P.push(q);}
 P.reverse();let a=P.slice(1).map((q,i)=>(q-P[i])/2);
 for(let i=0;i<d;i++)a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));
 let word="",b=a.slice(0,-1).reverse();
 if(a.at(-1)!==H||b.some(x=>x>1)||R[d][1]!==p||R[d+L-1][1]!==p||R[d+L][1]===p)throw Error("plateau");
 for(let j=0;j<L;j++){let v=0;for(let i=j;;i=(i-1)&j){v^=b[i];if(i===0)break;}word+=v;}
 if(word!==want)throw Error("pulse");
}
console.log(good.length,175-good.length);
```

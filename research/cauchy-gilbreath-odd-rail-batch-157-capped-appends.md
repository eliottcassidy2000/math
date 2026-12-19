# An odd Pascal rail factor renews the capped shield for 157 appends

[Exact dyadic rails](https://github.com/eliottcassidy2000/abstract-structures/blob/9e7042f5d952011d8f0c200d866407a0dd70194f/abstract-concepts/gilbreath-dyadic-batch-exact-pulse-reserve.md) turn the checkpoint at prime 299,903 into a 142-append certificate (32 then 110). The first batch need not be dyadic. A small odd factor changes the independent rail from a two-state prefix XOR to a fixed-order recurrence. Taking 96 first and 61 second certifies **157** successive apices for **every** appended half-gap sequence capped at 64. This concerns ordered apices and the same actual prefix; it does not prove global renewal.

For k=gm with g a power of two and m odd, the cooled binary identity is c₀=(1+S)^k c_k=(1+S^g)^m c_k. At each residue class modulo g, enumerate the 2^m choices of the first m cells. The coefficient of the last cell is one, so Lucas's rule determines the subsequent cell by the XOR of the old input and the earlier cells named by the submasks of m. Minimize the pulse count on each rail separately, then add the minima. This is a sharp lower bound using only the original cooled record; no assertion is made that every seed has a compatible capped prehistory. One can also query only a common-depth prefix or suffix of the newborn edge by changing which predicted cells are counted.

For k=96, g=32 and m=3, each rail needs just eight seeds: the next bit is the XOR of the three stored bits and the old bit. The [shared strip cooling inequality](https://github.com/eliottcassidy2000/abstract-structures/blob/42775245446f16504d6c437736c22f51982e1e0c/abstract-concepts/gilbreath-shared-binary-suffix-many-capped-appends.md) cools the first batch by depth 17,444. The exact cooled-record lower count is then **3,906**, while 61 new appends require **3,875**. The older triangular corner stays part of the read, just as in the dyadic case. The appended edge entries remain at most 64 because absolute difference preserves the cap.

```javascript
const X=300000, A=new Uint8Array(X+1), P=[];
for(let p=2;p<=X;p++)if(!A[p]){
  if(p>2)P.push(p);
  for(let j=p*p;j<=X;j+=p)A[j]=1;
}
const B=new Uint16Array(P.length);
let n=0,D=0,maxGap=0;
for(;P[n]!==299903;n++){
  let c=(P[n+1]-P[n])/2; D=0;maxGap=Math.max(maxGap,c);
  for(let j=0;j<=n;j++){
    const a=c;c=Math.abs(c-B[j]);B[j]=a;
    if(a>1)D=j+1;
  }
}

function C(k){return 2**Math.floor(Math.log2(k))*62+(k-1)*(k+2)/2+1;}
function reserve(k,d,end=n+k,start=d){
  const g=k&-k,m=k/g,mask=(1<<m)-1;let taps=0;
  for(let j=0;j<m;j++)if((j&m)===j)taps|=1<<j;
  const par=new Uint8Array(1<<m);
  for(let j=1;j<par.length;j++)par[j]=par[j>>1]^(j&1);
  let total=0;
  for(let r=0;r<g;r++){
    let best=Infinity;
    for(let seed=0;seed<=mask;seed++){
      let s=seed,i=d+r,ones=0;
      for(let j=0;j<m&&i<end;j++,i+=g)if(i>=start)ones+=(seed>>j)&1;
      for(;i<end;i+=g){
        const x=B[i-k]^par[s&taps];
        s=(s>>1)|(x<<(m-1));
        if(i>=start)ones+=x;
      }
      best=Math.min(best,ones);
    }
    total+=best;
  }
  return total;
}
let d=D,p=C(96);
while(p>0)p-=B[d++];
const W=reserve(96,d);
if(n!==25987||maxGap>64||D!==8||d!==17444||W!==3906||C(61)!==3875)
  throw Error("replay mismatch");
console.log({d,W,next:C(61)});

```

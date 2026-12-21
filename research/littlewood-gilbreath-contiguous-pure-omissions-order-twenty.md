# A minimal contiguous omission of twenty actual primes

Start with the true odd-prime prefix through **701**. Keep **853** next, omitting every one of the **20** primes strictly between them. The resulting half-gap is 76 and its Gilbreath bottom is **7**. Every one of the **1,048,575** proper deletion subsets stays binary at every retained append through 853.

This extends the contiguous witnesses in the [order-fifteen census](https://github.com/eliottcassidy2000/math/blob/5f129436159ae189a8dc2463b3cd478b73ecfc59/research/gauss-gilbreath-omission-census-order-fifteen-zero-tenth.md). Across the first 128 anchors, testing blocks where all k interior primes are optional and the next is pinned, the exact counts at k=16,17,18,19,20 are **3,1,5,0,1**. The rows below give anchor, pinned endpoint and overflowing full-mask height.

```
16: (523,641,6) (619,739,4) (661,787,4)
17: (577,683,4)
18: (547,659,2) (569,677,3) (607,733,3) (677,821,2) (691,827,2)
19: none
20: (701,853,7)
```

## A subset test that never assumes monotonicity

Compute the actual full merged gap first. If it fails, walk all increasing retained **interior** sequences. A bad intermediate bottom already proves nonminimality, since that sequence can be completed by keeping the pinned endpoint. Check the pinned endpoint as well except on the empty retained interior sequence (the full deletion mask). In a successful candidate with k optional points there are 2^k−1 nonempty interior sequences and exactly one pinning check for each. A one- or two-retained-point filter removes 114 of the 115 full-gap failures at order twenty before the full walk.

This is minimality on deliberately nonconsecutive prime tapes. There is no claim here about orders above twenty, about noncontiguous patterns of a given order, or about a failure of Gilbreath on all consecutive primes.

## Top coefficient by retained-count contraction

For a fixed retained count r, the prefix length a and pinned endpoint give one common binary contribution, and the j-th retained optional site has fixed Pascal weight binom(a+r,a+j) mod 2, as in the [equal-count view](https://github.com/eliottcassidy2000/math/blob/837553fc65df77df277fcef7b12c9cb7d1c15c5e/research/hardy-gilbreath-equal-count-optimal-width-and-cyclic-bank.md). Scan optional sites with a two-state parity counter for each possible retained rank. Skipping keeps the counter, taking raises its rank and applies precisely the named Pascal weight. This yields N_r, the number of parity-one tapes at retained count r, without enumerating subsets in the coefficient calculation.

Once literal minimality is known, proper heights equal their lifted parity. The **integer** top omission coefficient is therefore sum_r (−1)^r N_r + H−(H mod 2). The twenty-site witness has lifted-parity top coefficient **2,805** and integer height coefficient **2,811**. Thus this higher-order obstruction is not another example of top-coefficient cancellation. The contraction uses O(k³+ka) additions and Lucas tests for a block of k optional sites after a fixed prefix of length a; it prices the coefficient, not the literal minimality proof.

## Replay

```js

const P=[];for(let x=3;P.length<620;x+=2)if(P.every(p=>p*p>x||x%p))P.push(x);
function byCount(p,q,H){
 let a=P.indexOf(p)+1,k=P.indexOf(q)-a,values=[],top=0;
 for(let r=0;r<=k;r++){
  let m=a+r,f=0,D=Array.from({length:r+1},()=>[0,0]);D[0][0]=1;
  for(let i=0;i<a;i++)if((i&m)===i)f^=P[i]>>1&1;
  f^=q>>1&1;
  for(let i=0;i<k;i++)for(let j=Math.min(i,r-1);j>=0;j--){
   let w=((a+j)&m)===a+j?(P[a+i]>>1&1):0;
   D[j+1][w]+=D[j][0];D[j+1][w^1]+=D[j][1];
  }
  values.push(D[r][1^f]);top+=(r&1?-1:1)*D[r][1^f];
 }
 return {p,q,k,H,top:top+H-(H&1),parityTop:top,values};
}

function scan(k,N) {
 function append(E,x){let z=[x];for(let v of E){x=Math.abs(x-v);z.push(x)}return z;}
 let E=[],cases=[];
 for(let n=0;n<N;n++){
  if(n)E=append(E,(P[n]-P[n-1])/2);
  const goal=n+k+1,q=P[goal],full=append(E,(q-P[n])/2).at(-1);
  if(full<=1)continue;
  const A=Array.from({length:k+2},()=>new Int16Array(n+k+2));A[0].set(E);
  let nodes=0;
  function go(a,b,x,w){b[0]=x;for(let h=0;h<w;h++){x=Math.abs(x-a[h]);b[h+1]=x;}return x;}
  function early(){for(let i=n+1;i<goal;i++){
   if(go(A[0],A[1],(P[i]-P[n])/2,n)>1||go(A[1],A[2],(q-P[i])/2,n+1)>1)return false;
   for(let j=i+1;j<goal;j++)if(go(A[1],A[2],(P[j]-P[i])/2,n+1)>1||go(A[2],A[3],(q-P[j])/2,n+2)>1)return false;
  }return true;}
  if(!early())continue;
  function walk(last,r){
   for(let t=last+1;t<=goal;t++){
    if(t===goal&&r===0)continue;
    let x=go(A[r],A[r+1],(P[t]-P[last])/2,n+r);nodes++;
    if(x>1||t<goal&&!walk(t,r+1))return false;
   }return true;
  }
  if(walk(n,0))cases.push({p:P[n],q,k,full,nodes,top:byCount(P[n],q,full).top});
 }
 return cases;
}
for(const [k,ans] of [[16,[523,619,661]],[17,[577]],[18,[547,569,607,677,691]],[19,[]],[20,[701]]]){
 const r=scan(k,128);if(r.map(x=>x.p).join()!==ans.join())throw Error("cases");
 if(k===20&&(r[0].q!==853||r[0].full!==7||r[0].top!==2811||r[0].nodes!==2097150))throw Error("witness");
 console.log(k,r);
}

```

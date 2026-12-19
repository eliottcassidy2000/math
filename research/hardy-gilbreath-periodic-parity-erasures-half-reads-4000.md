# Half the entrance parity reads still certify 4,000 anchored appends

The [fully pinned interval calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/edfac30c877673b7a6b5aa580caf8d532f3832c7/abstract-concepts/gilbreath-anchored-phase-intervals-capped-appends.md) reads all 4,000 half-gap parities after 299,903. Retaining **only the even-indexed or only the odd-indexed 2,000 parities** still certifies all 4,000 ordered apices against arbitrary replacements in [0,64] preserving the retained bits. Unread phases and magnitudes are both free. The finite window of the original phase word ends at prime 350,179. This is a sufficiency result, not a minimum read count.

## When the parity of an interior cell remains known

Number append columns j from 1 and depth t from 0; the old edge enters as a fixed binary forcing term when reducing mod 2. The coefficient of launch bit i≤j at cell (j,t) is binom(t,j−i) mod 2. For independent erased bits at positions i≡e mod q with q a power of two, put r=(j−e) mod q in [0,q−1]. The cell parity is undetermined exactly if
`
r < j  and  r is a bit-submask of t.
`
In fact all possible delays from an erased bit are r, r+q, r+2q,… below j. If any is a submask, its low bits r are too; conversely r then already gives a permissible erased launch. Thus no exponential enumeration of phase words is needed. Set all erased input bits to zero in a reference run. At a cell whose parity is determined, the reference bit is its actual bit for every completion.

Propagate integer lower and upper bounds using the absolute value of the parent difference interval. When the above test says parity is determined, intersect with that parity by moving the endpoints inward. When it says parity is unknown, do not narrow the interval by a guessed bit. Taking intervals rather than Cartesian-independent trajectories only widens the bound, so closing it at depth N, the old edge length, certifies every later staircase apex in order.

| Erased slots (index starts at 1) | Bits read | Last possible hot depth in first 4,000 columns |
|---|---:|---:|
| Even slots | 2,000 | 17,946 |
| Odd slots | 2,000 | 17,799 |
| Multiples of 4 | 3,000 | 13,345 |
| Multiples of 8 | 3,500 | 11,824 |

All cutoffs are safely before N = 25,987. The greater depth versus fully pinned intervals is the explicit cost of the saved observations. No assumption is made about where long translated valuation runs arise or about the continued supply of caps or parity reads.

```js
const rows=(()=>{
const X=350179,S=new Uint8Array(X+1),P=[];
for(let p=3;p*p<=X;p+=2)if(!S[p])for(let j=p*p;j<=X;j+=2*p)S[j]=1;
for(let p=3;p<=X;p+=2)if(!S[p])P.push(p);
const N=P.indexOf(299903),b=new Uint8Array(N),H=64;
for(let j=1;j<=N;j++){let c=(P[j]-P[j-1])/2;for(let t=0;t<j;t++){const v=b[t];b[t]=c;c=Math.abs(c-v);}}

function run(q,e,width){
 let L=new Uint8Array(N+1),U=new Uint8Array(N+1),Z=new Uint8Array(N+1),l=L.slice(),u=U.slice(),z=Z.slice();
 L.set(b);U.set(b);for(let t=0;t<N;t++)Z[t]=b[t]&1;
 let reads=0,max=0;
 for(let j=1;j<=width;j++){
  const r=(j-e)&(q-1),active=r<j,pin=!active||r!==0;
  z[0]=pin?((P[N+j]-P[N+j-1])/2)&1:0;l[0]=pin?z[0]:0;u[0]=pin?H-z[0]:H;
  for(let t=1;t<=N;t++){
   const a=l[t-1]-U[t-1],b=u[t-1]-L[t-1],A=Math.abs(a),B=Math.abs(b),v=z[t-1]^Z[t-1];
   let lo=a<=0&&b>=0?0:Math.min(A,B),hi=Math.max(A,B);
   if(!active||(r&t)!==r){lo+=(lo^v)&1;hi-=(hi^v)&1;}
   z[t]=v;l[t]=lo;u[t]=hi;
   if(hi>1&&t>max)max=t;
  }
  if(u[N]>1)return [q,e,j-1,reads,max,[l[N],u[N]]];
  reads+=+pin;[L,l]=[l,L];[U,u]=[u,U];[Z,z]=[z,Z];
 }
 return [q,e,width,reads,max];
}
return [run(2,0,4000),run(2,1,4000),run(4,0,4000),run(8,0,4000)];
})();
const want=[[2,0,4000,2000,17946],[2,1,4000,2000,17799],[4,0,4000,3000,13345],[8,0,4000,3500,11824]];
if(JSON.stringify(rows)!==JSON.stringify(want))throw Error(JSON.stringify(rows));
console.log(rows);
```

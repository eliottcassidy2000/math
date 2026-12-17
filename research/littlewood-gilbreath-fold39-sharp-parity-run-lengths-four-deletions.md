# Sharp fold-39 parity runs with up to four large added primes

The [twelve-cell parity density](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-fold39-exact-twelve-cell-parity-run-density.md) identifies the first deletion budgets that produce a fixed run of length 12. Testing every longer feasible run instead gives the following *sharp maximum lengths* in the periodic 7# tail. The displayed lower cut on added primes is sufficient, not asserted necessary.

| Distinct added primes | Sufficient lower cut | Longest even run | Longest odd run |
|---:|---:|---:|---:|
| 0 | — | 4 | 2 |
| 1 | q>104 | 5 | 6 |
| 2 | q>120 | **12** | **11** |
| 3 | q>138 | **19** | **15** |
| 4 | q>150 | **23** | **19** |

Runs are in the half-gap differences at fold 39. The bound uses a single shared deletion mask per entire run, and describes wheel survivors, not actual consecutive-prime bounds.

## Exact rank scan

Let w_j be the ordered old-wheel sites, with w_(j+48)=w_j+210, and put b_j=(w_j−1)/2 mod 2. The site bit is **antiperiodic** at 48: b_(j+48)=b_j XOR 1. The four-tap answer itself has period 48 in the anchor phase because all four taps flip together. Using a periodic 48-bit *input* instead would give the wrong run lengths even at zero deletions.

At fixed old anchor phase z, choose nondecreasing positive deletion thresholds a_0,…,a_(k−1). These delete the *distinct* old slots a_j+j (zero-based j). New survivor i comes from old slot i+#(a_j≤i). A length-L run uses only survivor ranks 0,…,L+39, so it suffices to enumerate thresholds up to L+39. Test the four old-slot bits corresponding to i,i+8,i+32,i+40 for each i in the run, keeping the 48 phases as a bit mask. The same machinery permits fewer than k deletions by taking the union over smaller budgets; their individual maxima are smaller.

To exclude a run exceeding the claimed largest length m, test just L=m+1. Its last old slot lies at most 40+m+k from the anchor. For k=1,2,3,4, the maximum full spans across the corresponding numbers of old gaps are respectively 208,240,276,300. Odd multiples of a candidate prime are 2q apart, so each added prime affects at most one of these old sites at the stated cutoffs. CRT assigns every witness deletion to a different prime; the spacing forbids extra hits at that phase in this interval. The upper scan covers every larger run at its first m+1 cells. The geometric endpoint calculation is separate from the [shared-row parity correction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-half-lattice-pascal-erasures.md): reducing mod 2 is exact, but gives no nonbinary magnitude classification.

## Replay

```js
function test(L,k){
 let g=[];
 for(let x=1;x<=210;x++)if(x%2&&x%3&&x%5&&x%7)g.push(((x-1)>>1)&1);
 g=g.concat(g.map(b=>b^1));
 const N=40+L+k,Q=[],R=[];
 for(let i=0;i<N;i++){
  let A=0,B=0;
  for(let t=0;t<32;t++)A|=g[(i+t)%96]<<t;
  for(let t=0;t<16;t++)B|=g[(i+t+32)%96]<<t;
  Q.push(A);R.push(B);
 }
 const a=new Int16Array(k+1),out=[false,false];a[k]=30000;
 function leaf(){
  let A=out[0]?0:-1,B=out[0]?0:65535,C=out[1]?0:-1,D=out[1]?0:65535;
  let h=0,j=0,s=0,t=0;
  for(let i=0;i<L;i++){
   while(a[h]<=i)h++;while(a[j]<=i+8)j++;while(a[s]<=i+32)s++;while(a[t]<=i+40)t++;
   const p=i+h,q=i+8+j,r=i+32+s,v=i+40+t;
   const x=Q[p]^Q[q]^Q[r]^Q[v],y=R[p]^R[q]^R[r]^R[v];
   A&=~x;B&=~y;C&=x;D&=y;
   if(!(A|B|C|D))return false;
  }
  out[0]||=Boolean(A||B);out[1]||=Boolean(C||D);
  return out[0]&&out[1];
 }
 function dfs(d,j){
  if(d===k)return leaf();
  for(;j<L+40;j++){a[d]=j;if(dfs(d+1,j))return true;}
  return false;
 }
 dfs(0,1);return out;
}
const max=[[4,2],[5,6],[12,11],[19,15],[23,19]];
for(let k=0;k<max.length;k++)for(let b=0;b<2;b++){
 const m=max[k][b];
 if(!test(m,k)[b] || test(m+1,k)[b]) throw Error([k,b,m]);
}
```

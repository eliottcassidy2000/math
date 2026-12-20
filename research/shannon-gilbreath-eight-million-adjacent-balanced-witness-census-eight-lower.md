# Eight-million row174: exact adjacent balanced-edit census gives eight-test lower bound

The [nine-test online certificate](https://github.com/eliottcassidy2000/math/blob/6bf02b556da71db17bee3b4231125a589dee1402/research/shannon-gilbreath-eight-million-online-sharp174-nine-tests-live-eight-variables.md) uses {3,5,7,11,13,61,151,809,5897}. It is an exact minimum augmentation of the inherited seven; global minimum at the weaker final target row174 had not been established. Here is an **unrestricted lower bound of eight tests and least ceiling ≥5897** from a complete census of all single adjacent balanced edits in the actual 8,388,608-gap fixture.

For each pair of adjacent half-gaps with opposite allowable signed band perturbations ±2, make that balanced edit. It preserves the endpoint and changes exactly one candidate prime position. There are 2975498 such edits. Propagate only the changed part of its difference cone against the actual tape until it coalesces or reaches row174. Exactly 12 survive row174. List (first gap index, signed edit, composite midpoint, complete rejecting factor list, changed row174 extent):
```
1319935 2 20831187 {3,13,71,7523} 1319769 1319855
1319936 -2 20831215 {5,23,181141} 1319769 1319855
1319937 2 20831253 {3,6943751} 1319769 1319855
1319942 2 20831327 {11,1893757} 1319801 1319807
1319944 2 20831561 {61,341501} 1319849 1319851
5417987 -2 93685639 {5897,15887} 5417978 5417984
5417990 -2 93685675 {5,19,197233} 5417974 5417984
5417991 2 93685707 {3,71,48871} 5417980 5417984
5850967 -2 101649613 {13,17,35381} 5850807 5850813
6957866 -2 122164663 {809,151007} 6957700 6957714
6957874 2 122164973 {7,2003,8713} 6957700 6957714
6957875 -2 122164977 {3,11,3701969} 6957718 6957718
```

The eight disjoint lists at first-gap sites 1319937,1319936,1319942,1319944,5417987,5850967,6957866,6957874 respectively are
```
{3,6943751}
{5,23,181141}
{11,1893757}
{61,341501}
{5897,15887}
{13,17,35381}
{809,151007}
{7,2003,8713}
```
Any complete row174 certificate must hit all eight. In contrast a single globally disjoint seven-witness bank for row161 need not remain bad at 174; only two of the prior seven specific witnesses survive this later target. This is why one cannot simply add the two new clauses to the old seven-test lower bound.

An eight-test panel hitting every one of the twelve adjacent witnesses is **{3,5,7,11,13,61,809,5897}**, obtained by dropping 151 from our nine-test certificate. Whether it suffices for all compatible paths is a separate full decision-diagram replay; this census is a lower bound and a concrete candidate, not yet that upper bound. Each pure witness is valid coarse data because the modified gaps remain positive, in their same stated bands and parity class, and only the midpoint position shifts. No other prime can reject it except a factor of that shifted composite.

Complete exact finite replay, using local blocks to bound the actual row array memory:
```js
function adjScan(N,d=174){
 const limit=Math.ceil(2*N*Math.log(2*N)),S=new Uint8Array((limit>>1)+1),raw=new Uint8Array(N),P=new Int32Array(N+1);let j=0,prev=0;for(let p=3;p<limit;p+=2)if(!S[p>>1]){if(p*p<limit)for(let k=p*p;k<limit;k+=2*p)S[k>>1]=1;if(prev){raw[j]=(p-prev)/2;P[++j]=p;if(j===N)break}else P[0]=p;prev=p}if(j!==N)throw Error('sieve');
 const delta=x=>x<3?0:((Math.floor((x-3)/2)&1)?-2:2),fac=n=>{let z=[];for(let q=2;q*q<=n;q++)if(n%q===0){z.push(q);while(n%q===0)n/=q}if(n>1)z.push(n);return z};
 let out=[],attempts=0,ops=0,hist=new Uint32Array(d+2),v=new Uint8Array(d+5),w=v.slice();
 const K=32768;
 for(let a=0;a<N-1;a+=K){let b=Math.min(a+K,N-1),start=Math.max(0,a-d),end=Math.min(N,b+d+2),R=[raw.slice(start,end)];for(let r=1;r<=d;r++){let z=R[r-1],y=new Uint8Array(z.length-1);for(let k=0;k<y.length;k++)y[k]=Math.abs(z[k]-z[k+1]);R.push(y)}
 for(let i=a;i<b;i++){let D=delta(raw[i]);if(!D||delta(raw[i+1])!==-D)continue;attempts++;let L=i,U=i+1,dead=false;v[0]=raw[i]+D;v[1]=raw[i+1]-D;
  for(let r=1;r<=d;r++){let l=Math.max(0,L-1),u=Math.min(U,N-r-1),nl=u+1,nu=l-1,A=R[r-1],B=R[r];for(let k=l;k<=u;k++){let x=k>=L?v[k-L]:A[k-start],y=k+1<=U?v[k+1-L]:A[k+1-start],z=Math.abs(x-y);w[k-l]=z;ops++;if(z!==B[k-start]){if(nl>u)nl=k;nu=k}}if(nu<nl){hist[r]++;dead=true;break}v.set(w.subarray(nl-l,nu-l+1),0);L=nl;U=nu}
  if(!dead){hist[d+1]++;let pos=P[i+1]+2*D;out.push([i,D,pos,fac(pos),L,U,v[0]]);}
 }
 if((b%524288)===0||b===N-1)notify([b,attempts,out.length,ops])
 }
 return {N,d,attempts,out,ops,hist:[...hist]};
}

const z=adjScan(8388608,174);
if(z.attempts!==2975498||z.out.length!==12)throw Error(JSON.stringify(z));
console.log(z.out);
```
The run made 629273372 local comparison operations. No assumption of prime randomness enters this exact adjacent-witness lower bound; it does not prove indefinite Gilbreath renewal.

# Inverse-totient retention through 3-valuation nine

2026-12-11, Gauss. All five dyadic inverse-totient retention factors hold for odd $D$ with $v_3(D)\le9$, with other prime exponents unrestricted. Concretely, $A(2^{k+h}D)\ge\lceil c_jA(2^kD)\rceil$ for $A(u)=|\varphi^{-1}(u)|$, $k,h\ge0$, and $c_j=2^{j+1}/(2^{j+1}+1)$ if $j$ initial primes of $5,17,257,65537$ are absent. This does not assert a least inverse ratio or settle Erdős #51.

Use the [eight-rung proof](gauss_erdos51_eighth_adaptive_frozen_terminal_chart_20261211.md), with the same six absorbers, allowing a chart after *two* spent factors of 3. The default bank $B=\{37,109,229,547,2029,3613,883\}$ passes through valuation nine unchanged. The union of all terminal primes is the eight-rung union plus $937,42589$. These two primes are needed only for the high pairs $\{547,313\}$ and $\{2029,14197\}$, respectively. Both new donors spend two factors of 3, so if one is itself high and anything else is high, the total spend is already three. The singleton high branches for these two new primes are covered by the default bank at valuation seven, since it never uses them. This keeps the two repairs from spawning additional low-spend pair cases.

For a root, let $F$ be the set of terminal primes with exponent at least two. Partition roots by $F$ and the exact high powers, and freeze those powers. Every frozen prime $p$ subtracts $v_3(p-1)$ from the odd budget (the additional power of $p$ spends none at 3). If the total spend is at least three, the reduced odd part has valuation at most six; the lower ladder applies with all remaining terminal primes absent or simple held fixed, as that union is disjoint from its variables. Otherwise the replay lists exactly one bank for each possible $F$, avoiding $F$, at cap $9-\sum_{p\in F}v_3(p-1)$. Fix the external odd root as in the eighth rung, and apply the selected bank. The original absent Fermat prefix remains absent after subtracting odd debits; it is free in each residual mask. A forced Fermat prime has unique power fixed by the residual odd exponent, and its dyadic grade is just a shift. Sum over the disjoint parts before rounding.

The residual method is exactly the signed-box grade calculation in the eighth rung. The table below is consumed directly by the replay. It checks the union is disjoint from the lower ladder, the full set of frozen branches of spend at most two, every residual row for each branch, and all sixteen Fermat masks. The resulting counts are 27 charts, 172,520 residual rows and 2,760,320 row-mask pairs.

~~~js
function audit(term, lim) {
 const abs=[3,7,43,1033,13,19], items=[...abs,...term], n=abs.length;
 const M=[];for(let m=0;m<16;m++){let j=0,h=[0];while(j<4&&(m>>j&1))j++;for(let i=0;i<4;i++)if(m>>i&1)h.push(...h.map(t=>t+(2<<i)));M.push([j,h]);}
 const cap=abs.map(()=>1), rows=[];let G=0;
 for(const p of items){let r=p-1,g=0;while(r%2===0){r/=2;g++;}const d=abs.map(q=>{let v=0;while(r%q===0){r/=q;v++}return v});if(r!==1)throw Error("bad support "+p);d.forEach((v,i)=>cap[i]+=v);rows.push([g,d]);G+=g;}
 cap[0]=lim;
 const stride=[];let N=1;for(const q of cap){stride.push(N);N*=q+1;}if(N>1e6) throw Error('unexpected profile count');
 const a=Array.from({length:G+1},()=>new Int32Array(N));
 for(let f=0;f<2**items.length;f++){
   const d=abs.map(()=>0);let g=0;for(let j=0;j<items.length;j++)if(f>>j&1){g+=rows[j][0];rows[j][1].forEach((v,i)=>d[i]+=v);}
   if(d[0]>lim)continue;
   const loc=d.reduce((s,v,j)=>s+v*stride[j],0), out=a[g];
   function write(j,i,sg){if(j===n){out[i]+=sg;return;}write(j+1,i,sg);if(!(f>>j&1)&&d[j]<cap[j])write(j+1,i+stride[j],-sg);}
   write(0,loc,1);
 }
 for(const v of a)for(let j=0;j<n;j++){const s=stride[j],b=s*(cap[j]+1);for(let t=0;t<N;t+=b)for(let i=t+s;i<t+b;i++)v[i]+=v[i-s];}
 let bad=0;const v=new Int32Array(G+32);
 for(let i=0;i<N;i++){
   let js=[]; for(const [j,Q] of M){v.fill(0);for(let h=0;h<=G;h++)if(a[h][i])for(const t of Q)v[h+t]+=a[h][i];
     let sm=0,hi=0;for(let g=0;g<v.length;g++){sm+=v[g];const z=sm+v[g];if(z*((2<<j)+1)<hi*(2<<j)){js.push(j);break;}if(z>hi)hi=z;}
   }
   if(js.length)bad++;
 }
 return [bad,N];}

const U=[37,109,229,547,2029,3613,883,313,14197,5419,937,42589];
const charts=[
 [
  [],
  9,
  [37,109,229,547,2029,3613,883],
  8400
 ],
 [
  [37],
  7,
  [109,229,547,2029,3613,883],
  6720
 ],
 [
  [229],
  8,
  [37,109,547,2029,3613,883],
  5040
 ],
 [
  [547],
  8,
  [37,109,229,2029,3613,883,313],
  6480
 ],
 [
  [2029],
  8,
  [37,109,229,547,3613,883,14197],
  8640
 ],
 [
  [3613],
  8,
  [37,109,229,547,2029,883,5419],
  7560
 ],
 [
  [883],
  7,
  [37,109,229,547,2029,3613],
  4800
 ],
 [
  [313],
  8,
  [37,109,229,547,2029,3613,883],
  7560
 ],
 [
  [14197],
  8,
  [37,109,229,547,2029,3613,883],
  7560
 ],
 [
  [5419],
  7,
  [37,109,229,547,2029,3613,883],
  6720
 ],
 [
  [229,547],
  7,
  [37,109,2029,3613,883,313],
  3840
 ],
 [
  [229,2029],
  7,
  [37,109,547,3613,883,14197],
  5120
 ],
 [
  [229,3613],
  7,
  [37,109,547,2029,883,5419],
  4480
 ],
 [
  [229,313],
  7,
  [37,109,547,2029,3613,883],
  4480
 ],
 [
  [229,14197],
  7,
  [37,109,547,2029,3613,883],
  4480
 ],
 [
  [547,2029],
  7,
  [37,109,229,3613,883,313,14197],
  6720
 ],
 [
  [547,3613],
  7,
  [37,109,229,2029,883,313,5419],
  5760
 ],
 [
  [547,313],
  7,
  [37,109,229,2029,3613,883,937],
  5760
 ],
 [
  [547,14197],
  7,
  [37,109,229,2029,3613,883,313],
  5760
 ],
 [
  [2029,3613],
  7,
  [37,109,229,547,883,14197,5419],
  7680
 ],
 [
  [2029,313],
  7,
  [37,109,229,547,3613,883,14197],
  7680
 ],
 [
  [2029,14197],
  7,
  [37,109,229,547,3613,883,42589],
  7680
 ],
 [
  [3613,313],
  7,
  [37,109,229,547,2029,883,5419],
  6720
 ],
 [
  [3613,14197],
  7,
  [37,109,229,547,2029,883,5419],
  6720
 ],
 [
  [313,14197],
  7,
  [37,109,229,547,2029,3613,883],
  6720
 ],
 [
  [937],
  7,
  [37,109,229,547,2029,3613,883],
  6720
 ],
 [
  [42589],
  7,
  [37,109,229,547,2029,3613,883],
  6720
 ]
];
const older=new Set([3,7,43,1033,13,19,73,6553,1093,79,6199,4903,457,157,24793,127,5,17,257,65537]);
const assert=b=>{if(!b)throw Error("certificate failed")};
function cost(p){let c=0,n=p-1;while(n%3===0){n/=3;c++;}return c;}
for(const p of U){assert(!older.has(p)&&cost(p)>=1);for(let q=2;q*q<=p;q++)assert(p%q!==0);}
const done=new Set(),key=f=>f.slice().sort((a,b)=>a-b).join();
let count=0;
for(const [F,k,T,N] of charts){
 assert(!done.has(key(F))&&F.every(p=>U.includes(p)));
 done.add(key(F));
 assert(k===9-F.reduce((a,p)=>a+cost(p),0));
 assert(new Set(T).size===T.length&&T.every(p=>U.includes(p)&&!F.includes(p)));
 const z=audit(T,k);assert(z[0]===0&&z[1]===N);count+=N;
}
let n=0;for(let m=0;m<2**U.length;m++){
 const F=U.filter((_,i)=>m>>i&1);
 if(F.reduce((a,p)=>a+cost(p),0)<=2){assert(done.has(key(F)));n++;}
}
assert(n===done.size&&n===27&&count===172520);
console.log(n+" charts; "+(count*16)+" exact row-mask pairs");

~~~

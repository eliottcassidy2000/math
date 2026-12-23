# Pass208 — sixth-degree defect leaves a single prime exception
Roots: degree-book tripartite missing-edge closure, balanced factor spectra, cyclotomic norm-vs-field switch. Independent pure math.

Pass207's Weil semicircle bound for degree d=6 requires p-4<=15sqrt(p), so p<=232 (prime <=229). Enumerate all even degree-six defect polynomials A x⁶+B x⁴+C x²+D, A≠0, D=k(k−1) modp, complement k<=floor(p/2). Up to scaling the input, A needs only one representative per coset of sixth powers (at most six). The same integer range/sum test leaves candidates only at p11,13,17,19. Exact scan:
```js
for(let p=7;p<=233;p+=2){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0)||p-4>15*Math.sqrt(p))continue;
 let reps=[],seen=new Set;
 for(let a=1;a<p;a++)if(!seen.has(a)){reps.push(a);for(let x=1;x<p;x++){let y=x*x%p;seen.add(a*y*y%p*y%p)}}
 let y=Array.from({length:(p-1)/2},(_,i)=>(i+1)**2%p),y2=y.map(x=>x*x%p),y3=y.map((x,i)=>x*y2[i]%p);
 let sol=[];
 for(let A of reps)for(let B=0;B<p;B++)for(let C=0;C<p;C++)for(let k=2;k<=(p-1)/2;k++){
  let D=k*(k-1)%p,s=0,ok=true;
  for(let i=0;i<y.length;i++){let v=(p-(A*y3[i]+B*y2[i]+C*y[i]+D)%p)%p;if(v>=k){ok=false;break}s+=2*v}
  if(ok&&s===k*(k-1))sol.push([k,A,B,C,D]);
 }
 if(sol.length)console.log(p,sol.length,[...new Set(sol.map(x=>x[0]))])
}
```
Actual outputs: p11 9 polynomials sizes3,4,5; p13 20 sizes3,4,5,6; p17 4 size8; p19 7 sizes7,9. All other scanned primes zero.

Then check each subset at these small p and listed k containing 0 (translation preserves all moments). Compute c(a)=sum of difference indicators; find first nonzero even moment modulo p; degree6 requires m=p-7. Exact loop: for odd mask from 1 to 2^p−1, collect indices, skip wrong sizes, form c, compute Σ_a c(a)a^j modp for j=2,4,...,p−1, keep first nonzero j=p−7. Results: p11,17,19 none; p13 exactly 12 subsets containing0 of size3 and 36 of size6. Witnesses {0,1,4}, {0,1,2,4,5,8}. Thus rank p-8 occurs for p>=11 **iff p=13** (within the nontrivial offset-family condition; at p13 those witnesses attain it). The named full-set counts at p13 are 52 and 78 respectively by translation double counting; complements add corresponding sizes10 and7. This closes the next rank band by arithmetic coefficient scanning plus actual finite-set realization, rather than accepting every plausible polynomial.

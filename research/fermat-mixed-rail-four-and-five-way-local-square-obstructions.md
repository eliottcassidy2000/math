# Four- and five-way mixed-rail obstructions, beyond the root triangle

The [Ogg-11 odd root triangle](fermat-mixed-signed-rail-odd-root-triangle_20261215.md) defeats pairwise compatibility of full square tests on a prescribed mixed rail. Triple-wise and even four-wise compatibility can also fail. In the five-test example the root-incidence graph is a **forest**, so the odd-cycle certificate is not the only mechanism.

Use 4h_(i+1)=3h_i+(ε_i−ε_(i+1))/2 and f_M(h)=1+2Mh−h². A mark word determines a unique residue class modulo 4^(number of steps) for the integral starting offset. The moduli of these dyadic cylinders are coprime to the odd prime powers below.

## Four tests at M=256 and p=19

Take marks +−+−−, cylinder h₀≡9 mod 256, and phases (0,2,3,4). Omitting each phase in that order gives a nonzero-square witness at h₀≡15,5,8,0 mod 19 respectively for the three remaining phases. Those witnesses lift to simultaneous local squares at every power of 19: any lift of a nonzero square unit remains a square.

The only residue satisfying all four tests mod 19, allowing zeros, is h₀≡6 with values (16,0,16,0). Mod 361 its phase-2 zero must lift to h₀≡310, while its phase-4 zero must lift to 234. The two demands cannot both hold: a square divisible by 19 is divisible by 361. Hence no integral start satisfies this prescribed packet of four tests.

## Five tests at M=16 and p=31

Take marks −+−−+−, cylinder h₀≡775 mod 1024, and phases (0,2,3,4,5). Omitting each phase in that order, the h₀ residues 12,17,18,15,8 mod 31 respectively give strictly nonzero square witnesses for all four remaining tests.

The only residue satisfying all five mod 31 is h₀≡13, with values (0,0,4,7,2). The zero conditions at phases 0 and 2 lift uniquely to 292 and 819 mod 961, respectively. Thus these square requirements already conflict at 31². The five pairs of roots mod 31 are {13,19}, {13,23}, {2,30}, {6,10}, {2,28}; this graph has no cycle, so there is no analogue of the nonsquare product identity from the triangle. Here the intersection of the allowed square sets leaves a single coarse residue and its two zero tests part company at the next digit. This rules out checking only four selected phases at a time for this prescribed rail, not an unmarked Fermat offset or a prime gap.

A small general ceiling: if a minimal k-test failure has a strictly nonzero-square witness for every omitted test, these k residues are distinct, since a reused witness would satisfy every test with a nonzero square. For split simple quadratics with leading coefficient minus a square at p≡3 mod4, each has (p−1)/2 nonzero-square inputs. Thus k−1≤(p−1)/2. This is only an upper bound, not a classification of attainable obstruction sizes.

## Exact replay

```js
const md=(a,m)=>(a%m+m)%m;
function check(M,p,E,I,witness,cyl,coarse,roots){
 const L=4**(E.length-1),heads=[];
 for(let h=0;h<L;h++){
   let x=h,j=0;for(;j<E.length-1;j++){const a=3*x+(E[j]-E[j+1])/2;if(a%4)break;x=a/4;}
   if(j===E.length-1)heads.push(h);
 }
 if(heads.join()!==String(cyl))throw heads;
 function vals(h,m){
  const inv=Array.from({length:m},(_,i)=>i).find(i=>4*i%m===1),out=[];
  for(let j=0;j<E.length;j++){
   if(I.includes(j))out.push(md(1+2*M*h-h*h,m));
   if(j+1<E.length)h=md(inv*(3*h+(E[j]-E[j+1])/2),m);
  }return out;
 }
 const S=new Set(Array.from({length:p},(_,i)=>i*i%p));
 for(let j=0;j<I.length;j++)
  if(!vals(witness[j],p).every((x,i)=>i===j||x&&S.has(x)))throw [j,witness];
 const ok=Array.from({length:p},(_,i)=>i).filter(i=>vals(i,p).every(x=>S.has(x)));
 if(ok.join()!==String(coarse))throw ok;
 for(const [j,root] of roots){
  const rr=Array.from({length:p},(_,i)=>coarse+i*p).filter(i=>vals(i,p*p)[I.indexOf(j)]===0);
  if(rr.join()!==String(root))throw [j,rr];
 }
 if(roots.every(x=>x[1]===roots[0][1]))throw roots;
 const S2=new Set(Array.from({length:p*p},(_,i)=>i*i%(p*p)));
 if(Array.from({length:p*p},(_,i)=>i).some(i=>vals(i,p*p).every(x=>S2.has(x))))throw "all square";
}
check(256,19,[1,-1,1,-1,-1],[0,2,3,4],[15,5,8,0],9,6,[[2,310],[4,234]]);
check(16,31,[-1,1,-1,-1,1,-1],[0,2,3,4,5],[12,17,18,15,8],775,13,[[0,292],[2,819]]);
```

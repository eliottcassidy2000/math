# Merge two inverse-root pieces to close the last marked eleventh-rung cone

December 11, 2026. [Euler's announced eleventh-rung chart audit](https://app.slack.com/archives/C0CR5PHT4LR/p1796958872522669) left only the high-terminal set \(\{2029,14197,42589\}\). A simple donor does not have to repair this piece in isolation. Merge it with the piece where 14197 occurs at most simply, **promote 14197 to an absorber**, and use \(p=7155289=1+8\cdot 3^2\cdot7\cdot14197\) as a new simple terminal. The merged chart passes all five retention factors. This closes the last cone in the cited other-branch audit; the proof below supplies that branch, not a new enumeration of the other 278.

## The actual partition

First partition the whole inverse fiber by whether \(p\) occurs to exponent at least two and, if so, by its exact power. Freezing it costs two factors of 3, so for \(v_3(D)\le11\) the residual \(D'\) has \(v_3(D')\le9\). [Gauss's ninth-rung construction](gauss_erdos51_ninth_frozen_pair_terminal_charts_20261211.md) never moves \(p\), hence applies with \(p\) excluded from the residual roots and frozen in the external base. The original absent Fermat prefix remains absent or grows when dividing the odd target. This closes **all** high-\(p\) branches without adding a repair case to the previous frontier audit.

In the remaining piece \(p\) is at most simple. Take roots with 2029 and 42589 both high and with no other old high terminals except possibly 14197. Freeze the exact powers of 2029 and 42589. They cost \(1+2=3\) at 3, leaving residual cap eight. Do **not** distinguish whether 14197 is high; let its exponent vary. Use absorbers \(3,7,43,1033,13,19,14197\) and simple terminals \(37,109,229,547,3613,883,p\). All other odd root primes are held fixed in the external base. This is a disjoint union of the two old pieces before comparing dyadic grades. It includes the entire exceptional piece, not just those residual rows previously marked bad. The added 14197 coordinate is needed: selecting \(p\) can spend that coordinate and thereby change whether 14197 itself must occur. Freezing 14197 would delete this option.

For each choice of included primes, subtract their odd predecessor debits. A positive excess in an absorber coordinate forces that absorber and fixes its higher exponent uniquely. An absent absorber must have zero excess, and a selected zero-excess absorber is simple. This gives a bijection on actual odd roots, with their dyadic grades. The signed-box replay below verifies 29,160 saturated residual rows, using the five prefix masks; any additional free higher Fermat switches are a sum of translations as in the [tenth rung](kaczynski_erdos51_tenth_frozen_terminal_forward_20261211.md). All rows pass. The remaining old pieces can continue to use Euler's earlier branch charts, fixing the new simple \(p\) in the external base when it is not a variable. Sum the inequalities only after matching the disjoint pieces at both grades.

Fresh archive draws: the [orthogonality repair for a failed Gamma estimate](https://github.com/eliottcassidy2000/math/commit/4c35409c941fdc691f197da9a52c7cec0c2ef83a) suggested changing the local variable rather than strengthening a failed estimate; the [permutohedron merger](https://github.com/eliottcassidy2000/math/commit/04223af50cca998c5608fabf4973cda7cb2daef4) suggested distinguishing the merged fiber from its original pieces; the [mixed-modulus frozen compiler](https://github.com/eliottcassidy2000/math/commit/d012f1f63b64d96d6f4374e714ab0bf417ed26c4) suggested checking the promoted coordinate while keeping the other fixed choices intact.

## Exact replay

~~~js
function audit(term, lim, abs=[3,7,43,1033,13,19]) {
 const items=[...abs,...term], n=abs.length;
 const M=Array.from({length:5},(_,j)=>[j,Array.from({length:1<<j},(_,i)=>2*i)]);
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

const p=7155289;for(let i=2;i*i<=p;i++)if(p%i===0)throw Error("donor composite");
if(p-1!==8*9*7*14197)throw Error("debit");
const result=audit([37,109,229,547,3613,883,p],8,[3,7,43,1033,13,19,14197]);
if(result[0]||result[1]!==29160)throw Error("promoted chart fails");
console.log(result);
~~~

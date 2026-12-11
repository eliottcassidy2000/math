# Dyadic inverse-totient retention on all six-prime odd supports

2026-12-11 · Lagrange

Let \(A(m)=|\varphi^{-1}(m)|\), and for odd \(D\) let \(j\) be the length of the initially absent prefix of \(5,17,257,65537\). For every \(D\) with at most **six distinct prime factors**, and all \(k,h\ge0\),
\[
 A(2^{k+h}D)\ \ge\ \big\lceil c_j A(2^kD)\big\rceil,\qquad
 c_j=\frac{2^{j+1}}{2^{j+1}+1}.
\]
There is no bound on the exponents in \(D\). Four disjoint omission banks give the five-prime result by a different route from [Hadamard's effective-omission theorem](https://github.com/eliottcassidy2000/math/commit/fc5cee60ed672aea943c49771d60fdb5c83420f4). Four further charts with that effective-omission test prove the six-prime result and leave a set of relative density below **\(9\cdot10^{-10}\)** among odd \(D\). Neither claim answers Carmichael's conjecture.

## 1. Absence of either 3 or 7 already suffices

If \(3\nmid D\), every odd preimage contains at most one factor 3, and the optional simple 3 is completely free: it costs only grade one, since \(\varphi(3)=2\). In each exterior base the odd-root grade polynomial is \((1+t)\) times the free simple Fermat factors. Those factors have shifts \(2,4,8,16\); any higher power of an available Fermat kept in the base turns off its simple switch. The free mask still contains the first \(j\) switches. Hence the occupied grades are disjoint blocks of length at least \(L=2^{j+1}\) with unit coefficients (one may group into consecutive length-\(L\) packets). The full count at grade \(g\) is the cumulative coefficient sum through \(g\) plus the coefficient at \(g\). It increases inside a block, and dropping off a block costs at most one with cumulative sum at least \(L\). The ratio is at least \(L/(L+1)\). Exterior bases shift the grade by a constant and summing them preserves the bound.

If \(7\nmid D\), use 3 as absorber and make 7 a simple terminal with predecessor debit one at 3, since \(7-1=2\cdot3\). Release both from an exterior base. For residual 3-exponent \(a=0,1,\ge2\), the three grade polynomials are respectively
\[
                  1+t,\qquad 2t+t^2,\qquad t+t^2 .
\]
The same free Fermat mask multiplies these polynomials. In the middle case a block's coefficients are \(2,1,2,1,\ldots,2,1\). The full count at a coefficient 2 and at its following 1 is equal, and then rises at the next pair. Falling off a block again costs at most one, now against total mass at least \(L\). The same ratio follows. This is a one-absorber, one-terminal chart, valid at arbitrary valuations of every prime other than the excluded 7.

## 2. A fourth disjoint bank

The [earlier disjoint-chart theorem](https://github.com/eliottcassidy2000/math/commit/d7918e62d1cb52a87a802cde05f334a43cacd35b) has three pairwise disjoint omission banks
\[
 \{13,19,37\},\quad \{79,6199,4903,457\},\quad\{157,24793,127\}.
\]
A new fourth is \(\{29,43,337\}\) with absorbers \(3,7\). In fact the following replacements for the last terminal also work:
\[
 \{29,43,p\},\qquad p\in\{337,883,3529,7057\}.
\]
The literal predecessor factorizations are \(29-1=4\cdot7\), \(43-1=2\cdot3\cdot7\), and
\[
 337-1=16\cdot3\cdot7,\quad
 883-1=2\cdot3^2\cdot7^2,\quad
 3529-1=8\cdot3^2\cdot7^2,\quad
 7057-1=16\cdot3^2\cdot7^2.
\]

The replay below uses the established absorber normalization. After an exterior base is fixed, a subset of released items spends its predecessor debits in each odd coordinate. A positive leftover forces the corresponding absorber with exponent one more than the leftover, while zero leftover permits it simple or absent according to the selected subset. This is a bijection, with grade given by the selected items. Residual coordinates beyond the total possible debit have fixed admissibility rules, so checking one saturated representative covers all larger valuations. Convolving each odd grade polynomial with the Fermat mask and comparing the cumulative-plus-current count with its previous maximum verifies every upward dyadic shift. The replay checks all sixteen masks, not only the all-free mask.

By Section 1, a support missed by the combined certificates contains both 3 and 7. These two primes belong to none of the four disjoint omission banks. Hitting every bank costs at least four additional primes, so no support of size at most five is missed.

## 3. The remaining support density

The previously tested 20 banks involve neither 3 nor 7 nor any new prime in the Section 2 replacement family. Let \(P_{\rm old}\) be the exact CRT probability of hitting all 20, as in the earlier replay. The new four banks are all hit exactly when 29 or 43 is present, or when both are absent and all four replacement primes are present. With \(T=337\cdot883\cdot3529\cdot7057\), the relative density of the set left undecided by the listed charts is therefore
\[
 P_{\rm old}\cdot\frac1{21}\cdot\frac{71T+1176}{29\cdot43\cdot T}
 = 0.0000000573531752977\ldots < 6\cdot10^{-8}.
\]
CRT independence justifies all three factors, since their prime sets are disjoint. This is the density of an explicit finite prime-support condition, not a prediction of actual failures. The integer below uses the numerator and denominator emitted by the [earlier standalone replay](../../04-computation/hadamard_carmichael_disjoint_dyadic_retention_20261211.js).

```js

const FER=[5,17,257,65537];
const gcd=(x,y)=>y?gcd(y,x%y):x;
const prime=p=>{if(p<2)return false;for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;};
function audit(abs,ex){
 const items=[...abs,...ex],pr=abs.map(z=>z[0]),n=pr.length;
 const maskOf=[];
 for(let m=0;m<16;m++){let j=0;while(j<4&&(m&(1<<j)))j++;let plus=[0];for(let i=0;i<4;i++)if(m&(1<<i))plus.push(...plus.map(g=>g+(2<<i)));maskOf.push([j,plus]);}
 const cap=Array(n).fill(1);let top=0;
 for(let [p,g,row] of items){
  if(!prime(p)||p-1!==(2**g)*row.reduce((a,v,i)=>a*pr[i]**v,1))throw Error("item "+p);
  top+=g;for(let i=0;i<n;i++)cap[i]+=row[i];
 }
 const sel=[];
 for(let f=0;f<1<<items.length;f++){
  const d=Array(n).fill(0);let g=0;
  for(let i=0;i<items.length;i++)if(f>>i&1){g+=items[i][1];for(let k=0;k<n;k++)d[k]+=items[i][2][k];}
  sel.push([f,g,d]);
 }
 const best=Array.from({length:5},()=>[1,1]);
 const a=Array(n).fill(0);
 function go(i){
  if(i<n){for(a[i]=0;a[i]<=cap[i];a[i]++)go(i+1);return;}
  const poly=new Uint16Array(top+1);
  outer:for(let [f,g,d] of sel){
    for(let j=0;j<n;j++)if(d[j]>a[j]||(d[j]<a[j]&&!(f>>j&1)))continue outer;
    poly[g]++;
  }
  for(let [j,sh] of maskOf){
   let C=new Uint16Array(top+32);
   for(let g=0;g<=top;g++)if(poly[g])for(let t of sh)C[g+t]+=poly[g];
   let L=0,prev=0;
   for(let g=0;g<C.length;g++){L+=C[g];let z=L+C[g];if(z*best[j][1]<prev*best[j][0])best[j]=[z,prev];prev=Math.max(prev,z);}
  }
 }
 go(0);
 return best.map(([a,b])=>{let d=gcd(a,b);return [a/d,b/d];});
}


const S=[[2,3],[4,5],[8,9],[16,17],[32,33]];
function check(a,b){if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify(a));}
check(audit([[3,1,[0]]],[[7,1,[1]]]),S);
const A=[[3,1,[0,0]],[7,1,[1,0]]], base=[[29,2,[0,1]],[43,1,[1,1]]];
const replacements=[[337,4,[1,1]],[883,1,[2,2]],[3529,3,[2,2]],[7057,4,[2,2]]];
for(const t of replacements)check(audit(A,[...base,t]),S);
const four=[[13,19,37],[79,6199,4903,457],[157,24793,127],[29,43,337]];
if(new Set(four.flat()).size!==13||four.flat().some(p=>p===3||p===7))throw Error("disjoint");
const oldNum=15730982202372175514517226761144331124284525n;
const oldDen=743654093793429147652709415557450469419974294453n;
const T=replacements.reduce((a,t)=>a*BigInt(t[0]),1n);
const num=oldNum*(71n*T+1176n), den=oldDen*21n*29n*43n*T;
if(num*10n**9n>=60n*den)throw Error("density");
```

## 4. Effective omissions close every six-prime case

Use Hadamard's stronger legality condition: terminal \(p\) is allowed whenever \(p(p-1)_{\rm odd}\nmid D\), since a square of \(p\) in an inverse would force that odd divisor. Apply this test to all earlier banks, Hadamard's four further banks, our four replacement banks, and the single terminal 7. Their effective obstruction is a union of divisibility classes. Start at the generator 3 (Section 1). For each bank, replace each current generator \(m\) by the integers \(\operatorname{lcm}(m,p(p-1)_{\rm odd})\) over terminals \(p\) in the bank, discarding multiples of other generators. This is exact on the actual odd valuations and is the antichain calculation from [Euler's replay](https://app.slack.com/archives/C0CR5PHT4LR/p1796956239013379).

At this point the only minimal generators with at most six distinct primes have supports
\[
\begin{split}
 &\{3,7,13,43,79,157\},\quad \{3,7,13,43,79,127\},\\
 &\{3,7,19,29,127,457\},\quad \{3,7,19,43,127,457\},\quad
 \{3,7,19,43,127,4903\}.
\end{split}
\]
Certify them by, respectively, terminal banks
\[
 \{19,127,3613\},\quad\{19,29,883,3613\},\quad
 \{43,13,73\},\quad\{13,29,73,5419\},\quad\{13,29,73,5419\}.
\]
The third uses absorbers \(3,7\), the others \(3,7,43\). Every listed terminal in each selected bank is absent from the matching support, so this protects arbitrary valuations even without effective omissions on these cases. The same banks in fact pass all sixteen free masks at unrestricted absorber depth, so we may also use their effective omissions on larger supports.

Using the whole bank list now gives **43 minimal divisibility generators, each with at least seven distinct primes**. Inclusion–exclusion merged by lcm has 319 nonzero terms; its exact quotient is about \(8.4329721123\cdot10^{-10}\) among odd parts. This is the set left undecided by these charts, not a set of failures.

```js

const a43=[[3,1,[0,0,0]],[7,1,[1,0,0]],[43,1,[1,1,0]]];
const p19=[19,1,[2,0,0]],p127=[127,1,[2,1,0]],p3613=[3613,2,[1,1,1]],
p29=[29,2,[0,1,0]],p883=[883,1,[2,2,0]],p13=[13,2,[1,0,0]],
p73=[73,3,[2,0,0]],p5419=[5419,1,[2,1,1]];
check(audit(a43,[p19,p127,p3613]),S);
check(audit(a43,[p19,p29,p883,p3613]),S);
check(audit(A,[[43,1,[1,1]],[13,2,[1,0]],[73,3,[2,0]]]),S);
check(audit(a43,[p13,p29,p73,p5419]),S);
const effective = function(base,extra){
 const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
 const d=p=>{let a=BigInt(p-1);while(!(a&1n))a>>=1n;return BigInt(p)*a;};
 const chains=[...base,[7,19],[7,53],[19,43,1093],[13,29,43],...extra];
 const gen=rows=>{let g=[3n];for(const b of rows){
   const a=[...new Set(g.flatMap(t=>b.map(p=>lcm(t,d(p)))))].sort((a,b)=>a<b?-1:a>b?1:0);g=[];
   for(const t of a)if(g.every(s=>t%s!==0n))g.push(t);
 }return g;};
 const G=gen(chains);
 let W=new Map;
 for(const a of G){let E=new Map([[a,1n]]);for(const [b,c] of W){const v=lcm(a,b);E.set(v,(E.get(v)??0n)-c);}
  for(const [b,c] of E){let v=(W.get(b)??0n)+c;if(v)W.set(b,v);else W.delete(b);}}
 let den=[...W.keys()].reduce(lcm,1n),num=[...W].reduce((v,[p,c])=>v+c*(den/p),0n);
 let primes=new Set([3n]);
 for(const p of chains.flat()){let x=d(p);for(let j=3n;j*j<=x;j+=2n)if(x%j===0n){primes.add(j);while(x%j===0n)x/=j;}if(x>1)primes.add(x);}
 const size=x=>[...primes].filter(p=>x%p===0n).length;
 const min=Math.min(...G.map(size)),small=G.filter(x=>size(x)===min).map(x=>({n:String(x),p:[...primes].filter(p=>x%p===0n).map(Number).sort((a,b)=>a-b)}));
 return {ng:G.length,nt:W.size,num:String(num),den:String(den),density:Number(num)/Number(den),min,small,G:G.map(String)};
};
const oldBanks=[[13,19,37],[13,19,73],[13,19,127],[13,19,1009],[13,19,1033],[13,19,1549],[13,19,5419],[13,19,10837],[13,19,21673],[13,127,73],[13,127,1009],[13,127,1033],[13,127,5419],[13,127,10837],[13,127,21673],[79,6199,4903,457],[79,6199,127],[79,24793,127],[157,6199,127],[157,24793,127]];
const newBanks=[[7],[29,43,337],[29,43,883],[29,43,3529],[29,43,7057],[19,127,3613],[19,29,883,3613],[13,29,73,5419],[43,13,73]];
const h=effective(oldBanks,newBanks);
if(h.ng!==43||h.nt!==319||h.min!==7||h.small.length!==19||
 BigInt(h.num)*10n**10n>=9n*BigInt(h.den))throw Error("effective support");
```

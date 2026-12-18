# Speed and relative spacing for common admissible probes of the hard pair

For the two original Gilbreath half-gap words A=(1,2,1,2,3,1) and B=(3,2,1,2,3,1), demand positive alternating odd-first probes and that the entire extended tape on each side be admissible for every prime. The exact latency frontier is:

| Cap | First separating append | Number of earliest words | Least positive admissible separation of disjoint windows among earliest words |
|---:|---:|---:|---:|
| 5 | none | 0 | — |
| 6 | 9 | 1 | 776 |
| 7 | 9 | 2 | 776 |
| 8 | 9 | 4 | 776 |
| 9 | 8 | 3 | 776 |
| 10 | 6 | 16 | 146 |

Cap 5 was excluded [previously](https://github.com/eliottcassidy2000/math/blob/82702200e176ba3477bca27c0a16ed5854b4f9e4/research/gilbreath-width-six-hard-pair-joint-prime-admissible-probe.md); cap 6's original spacing calculation is [here](https://github.com/eliottcassidy2000/math/blob/387a37f9bb93c6764b15b6e17c08c410c1814349/research/gilbreath-hard-pair-probe-lifetime-and-relative-shift.md). For a concrete new word, (5,10,5,6,3,4) separates at the propagation floor of six appends, with outputs 2 and 0. Its first interval spans 86 and its second starts 146 later. The 26-site union is admissible. Cap 10 is the least cap that achieves the propagation floor, and every higher cap can reuse it.

The replay retains all allowable prefixes, discards a word when either cumulative residue list covers a wheel, and checks the far-end outputs immediately. For the spacing column, take a difference of safe translations at each prime and combine by CRT, as in the relative-shift test. All admissible words at the checked depths are covered by primes through 31 because the union has at most 32 sites. Positivity and disjointness require that the B start exceed the final A site. This is an exact finite admissibility statement, not a claim that the displayed prime extensions have been realized.

```js
const A=[1,2,1,2,3,1],B=[3,2,1,2,3,1],P=[2,3,5,7,11,13,17,19,23,29,31];
const sites=w=>w.reduce((a,x)=>(a.push(a.at(-1)+2*x),a),[0]);
const miss=(S,p)=>Array.from({length:p},(_,i)=>i).filter(i=>S.every(x=>(x+i)%p));
const ok=w=>P.every(p=>p>w.length+1||miss(sites(w),p).length);
const fold=(s,x)=>[Math.abs(x-s[0]),...s.slice(1).map((v,i)=>Math.abs(v-s[i]))];
function spacing(S,T){
 let C=[0],m=1;
 for(const p of P){
  const D=new Set(miss(S,p).flatMap(a=>miss(T,p).map(b=>(b-a+p)%p)));
  if(D.size===p)continue;
  C=C.flatMap(c=>Array.from({length:p},(_,i)=>c+m*i).filter(x=>D.has(x%p)));
  m*=p;
 }
 return Math.min(...C.map(c=>c+m*Math.max(0,1+Math.floor((S.at(-1)-c)/m))));
}
const reference=[[9,1,776],[9,2,776],[9,4,776],[8,3,776],[6,16,146]];
for(let cap=6;cap<=10;cap++){
 let Q=[{w:[],a:A,b:B}];
 for(let i=0;i<9;i++){
  let H=[],R=[];
  for(const u of Q)for(let x=1+i%2;x<=cap;x+=2){
   const w=u.w.concat(x);
   if(!ok(A.concat(w))||!ok(B.concat(w)))continue;
   const a=fold(u.a,x),b=fold(u.b,x);
   if(a[5]!==b[5])H.push(w);else R.push({w,a,b});
  }
  if(H.length){
   const out=[i+1,H.length,Math.min(...H.map(w=>spacing(sites(A.concat(w)),sites(B.concat(w)))))];
   if(String(out)!==String(reference[cap-6]))throw Error([cap,out]);
   break;
  }
  if(i===8)throw Error("no separator");
  Q=R;
 }
}
```

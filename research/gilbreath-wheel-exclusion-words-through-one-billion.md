# The four marked Gilbreath words through one billion

This extends the [consecutive-prime scan through twenty million](https://github.com/eliottcassidy2000/math/blob/3790cd15ce38c9bffb024c6359375aca3e9e32cd/research/gilbreath-wheel-word-repairs-on-actual-primes-through-twenty-million.md). A word occurrence uses consecutive primes starting at p≥5 and includes reversal and swapping 1↔2. A common-residue occurrence requires all successive absolute half-gap differences to have one residue modulo 3. No gap cap is imposed during the search. This is a finite census, not a uniform Gilbreath result.

| prime cutoff | primes scanned | 12-vertex words | common at length 12 | 19-vertex words | 27-vertex words | 35-vertex words |
|--:|--:|--:|--:|--:|--:|--:|
| 20,000,000 | 1,270,605 | 2,938 | 15 | 26 | 0 | 0 |
| 50,000,000 | 3,001,132 | 6,463 | 35 | 62 | 0 | 0 |
| 100,000,000 | 5,761,453 | 12,400 | 73 | 108 | 0 | 0 |
| 250,000,000 | 13,679,316 | 28,519 | 162 | 213 | 0 | 0 |
| 500,000,000 | 26,355,865 | 53,539 | 303 | 425 | 0 | 0 |
| 1,000,000,000 | 50,847,532 | 100,944 | 548 | 837 | 1 | 0 |

No 19-vertex or 27-vertex occurrence has a common residue through this cutoff. The first 12- and 19-vertex starts remain 71 and 627257. The first and only 27-vertex start in this prefix is **882035639**, in the letter-swapped orientation. Its last prime is 882036083. Its half-gaps are
```
1,20,1,18,2,9,1,5,13,5,12,4,3,2,9,4,3,32,12,10,20,4,14,6,1,11
```
and its 25 absolute-difference residues contain 14 ones and 11 twos (zeros: none). The complete 27-prime block was independently rechecked by trial division through the square root of each integer in the short interval. It witnesses occurrence of the residue word, not a wheel-admissible repair in a common-residue branch.

Among the 548 common-residue length-12 occurrences, 447 have residue 1 and 101 residue 2. In residue 1 the minimum observed defect count is **two**, at 156142967 with half-gap cap 25; the minimum observed cap is **eight**, at 12370607 (six defects) and 649797899 (three). In residue 2 the minimum defect count is **four**, at 214468213, 453541889 and 522677587; the minimum cap is **eleven**, at 470615911 with five defects. The minimum cap and defect budget are not in general achieved at the same occurrence. A defect means an absolute difference strictly greater than c in its common residue c, as in the companion finite wheel work.

## Exact segmented replay

The search keeps four rolling binary encodings of the words and a 64-entry ring of recent primes and gaps. It uses only exact integer computations in the range of JavaScript Number: the largest rolling value before reduction is below 2^36. The sieve is segmented on odd integers. The check at 20 million independently reproduces the older word counts and the known 15 common-residue hits.

```javascript
function scan(N,checks){
 const words=['121212122112','1121212112122112122','121121211221122112121122121','11221212121212212212112211212121121'];
 const flip=s=>Array.from(s,z=>z==='1'?'2':'1').join('');const rev=s=>Array.from(s).reverse().join('');
 const lens=words.map(s=>s.length),bounds=lens.map(n=>2**n);
 const klass=words.map(s=>new Set([s,flip(s),rev(s),rev(flip(s))].map(z=>parseInt(z.replaceAll('1','0').replaceAll('2','1'),2))));
 const window=lens.map(()=>0), counts=lens.map(()=>0), first=lens.map(()=>0), common=lens.map(()=>[]), byWord=lens.map(()=>({}));
 const pp=new Uint32Array(64),gap=new Uint32Array(64);const sp=[];let n=0,cur=0,last=0,ck=0;
 const small=new Uint8Array(1+Math.floor(Math.sqrt(N)));
 for(let p=3;p<small.length;p+=2)if(!small[p]){sp.push(p);for(let q=p*p;q<small.length;q+=2*p)small[q]=1;}
 const B=1<<20;
 function add(p){
  const j=n%64;pp[j]=p;if(n)gap[(j+63)%64]=(p-last)/2;last=p;
  const bit=p%3-1;
  for(let a=0;a<4;a++){window[a]=(2*window[a]+bit)%bounds[a];const l=lens[a];if(n+1<l||!klass[a].has(window[a]))continue;
   const i=n+1-l,start=pp[i%64];if(!first[a])first[a]=start;
   counts[a]++;byWord[a][window[a]]=(byWord[a][window[a]]??0)+1;
   const c=Math.abs(gap[(i+1)%64]-gap[i%64])%3;let ok=true,B=0,e=0;
   for(let t=i;t<i+l-2;t++){let u=gap[t%64],v=gap[(t+1)%64],d=Math.abs(u-v);if(d%3!==c){ok=false;break}B=Math.max(B,u,v);e+=(d>c);}
   if(ok)common[a].push([start,p,c,B,e]);
  }n++;
 }
 for(let lo=5;lo<=N;lo+=2*B){
  const max=Math.min(N,lo+2*(B-1));const sz=Math.floor((max-lo)/2)+1;const flags=new Uint8Array(sz);
  for(let p of sp){if(p*p>max)break;let j=Math.max(p*p,Math.ceil(lo/p)*p);if(j%2===0)j+=p;for(j=(j-lo)/2;j<sz;j+=p)flags[j]=1;}
  for(let j=0;j<sz;j++)if(!flags[j]){const p=lo+2*j;while(ck<checks.length&&p>checks[ck]){report(checks[ck++],n,counts,first,common,byWord);}add(p);}
 }
 while(ck<checks.length)report(checks[ck++],n,counts,first,common,byWord);
}
function report(N,n,counts,first,common,byWord) {
  console.log({N,n,counts:[...counts],first:[...first],
               commonCounts:common.map(a=>a.length),longCommon:common.slice(1)});
  if (N!==1e9) return;
  console.log(byWord);
  for(const c of [1,2]){
    let a=common[0].filter(z=>z[2]===c);
    let b=Math.min(...a.map(z=>z[3])),e=Math.min(...a.map(z=>z[4]));
    console.log(c,a.length,b,e,a.filter(z=>z[3]===b),a.filter(z=>z[4]===e));
  }
}
scan(1e9,[20e6,50e6,100e6,250e6,500e6,1e9]);
```

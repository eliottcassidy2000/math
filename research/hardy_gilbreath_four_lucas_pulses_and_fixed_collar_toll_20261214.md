# A 15-bit Lucas veto forces four pulses on the actual prime tape

Extend [Kaczynski's aligned low-word multiplicity](https://github.com/eliottcassidy2000/math/blob/b0f10fc2b1fc74566962aef05f40f3175698941f/research/gilbreath_borrow_aligned_lucas_pulse_multiplicity_20261214.md) and [Euler's original alignment](https://github.com/eliottcassidy2000/abstract-structures/blob/24eaf880352b161b90d1cd4ff60cbe0bd4aea32b/cards/marked-ray-escape/gilbreath-sheared-pascal-support-certificate.md). A pulse remains in the same high Newton slot throughout the retained low interval. For a length-L motif, split the consecutive low arguments using a modulus M₀ equal to the next power of two at least L. The window crosses at most one M₀ boundary. Allow each part an independent gate and hold the low submask fixed. This **enlarges** the possible single-pulse language; a word absent from the XOR of three enlarged single pulses is also absent from every physical sum of at most three pulses. The all-zero word is in the enlarged language.

For L=15 and M₀=16 there are 212 single words, 9,715 two-pulse words, and 32,756 three-pulse words. The complementary 12 words are:
```
110110100110110
110110110110110
110101001001001
101111100101001
101101101101101
101101111101101
100101001111101
100100100101011
011011001011011
011011011011011
111011011010111
111010110110111
```
The set is closed under reversal. All widths from 9 through 14 have full three-pulse coverage in the enlarged language; shorter words follow by restriction. This is sharp for this finite *relaxation*, not a minimum among all ways of exploiting the physical pulse constraints.

## Actual-prime minima

Count high slots whose low phase contains one of the 12 words wholly inside a retained chunk, and minimize over the same borrow shifts and block starts as the preceding certificate. The unconditional, exact finite prefix results are:

| P,M,r | prime labels read | minimum four-pulse slots | minimizing (s,w) found | old toll floor | new toll floor |
|---|---:|---:|---|---:|---:|
| 128,1024,63 | 262272 | 2 | (101,126) | 2143 | 2145 |
| 512,2048,255 | 2097664 | 98 | (390,646) | 5156 | **5254** |

For each slot the sum of the lower-bound flags for at least one, two, three and four required pulses is a valid pulse lower bound even if the computational motif flags are not nested. Thus the minimum of the new count can safely be added to the previous lower bound even though their minimizing alignments need not coincide. With the same newest-256 and earlier-last-black-depth≤255 condition and n≥2,097,919, the [first-failure collar](https://github.com/eliottcassidy2000/abstract-structures/blob/48e23da31407487d90471e1d359cf2c5fba9/cards/marked-ray-escape/gilbreath-first-failure-terminal-collar.md) would require a half-gap at least 5,256 and actual prime gap **10,512**. The moving last-black depth problem is untouched.

## Replay

The language test and bitset trie below are standalone JavaScript. The row transforms and physical chunk choices reuse the two cited certificates. The enlarged language acts on ordinary contiguous low arguments, never concatenating two separated physical chunks into a manufactured motif.

```js
function bad(L){
 let M=2**Math.ceil(Math.log2(L)),one=new Set();
 for(let j=0;j<M;j++)for(let s=0;s<M;s++)for(let g=0;g<4;g++){
  let b=0;for(let i=0;i<L;i++){let a=s+i;if((g>>(a>=M?1:0)&1)&&((j&(a%M))===j))b|=1<<i;}
  one.add(b);
 }
 let two=new Set();for(const a of one)for(const b of one)two.add(a^b);
 let f=new Uint8Array(1<<L);for(const a of one)for(const b of two)f[a^b]=1;
 return [...f.keys()].filter(i=>!f[i]).map(i=>i.toString(2).padStart(L,'0').split('').reverse().join(''));
}
function proof(P,M,r,pats) {
 const N=P*(2*M+1), lim=Math.ceil(N*(Math.log(N)+Math.log(Math.log(N))+1)),z=new Uint8Array((lim>>1)+1),a=new Uint8Array(N);let m=0;
 for(let p=3;p*p<=lim;p+=2)if(!z[p>>1])for(let j=p*p;j<=lim;j+=2*p)z[j>>1]=1;
 for(let p=3;p<=lim&&m<N;p+=2)if(!z[p>>1])a[m++]=(p>>1)&1;if(m<N)throw Error("sieve");
 const mask=(1n<<BigInt(M))-1n,C=Array.from({length:P},()=>[]);
 for(let y=0;y<P;y++){let x=0n;for(let t=0;t<=2*M;t++){x=((x<<1n)|BigInt(a[t*P+y]))&mask;if(t>=M-1){let v=x;for(let j=1;j<M;j*=2)v=(v^(v<<BigInt(j)))&mask;C[y].push(v)}}}
 const nodes=[[null,null,false]];for(const pat of pats){let j=0;for(const d of pat){const k=+d;if(nodes[j][k]===null){nodes[j][k]=nodes.length;nodes.push([null,null,false]);}j=nodes[j][k];}nodes[j][2]=true;}
 const hpc=Array.from({length:128},(_,i)=>i.toString(2).replaceAll("0","").length);function pop(x){let n=0;const s=x.toString(16);for(let i=0;i<s.length;i++)n+=hpc[s.charCodeAt(i)-(s.charCodeAt(i)<58?48:87)];return n;}
 function mk(w){const A=C.map(c=>c[w]),neg=A.map(x=>mask^x),m=pats[0].length,out=[];
 function dfs(j,h,y,v){if(!v)return 0n;const [b,c,f]=nodes[j];if(f)return v;let a=0n;if(b!==null)a|=dfs(b,h+1,y,v&neg[y+h]);if(c!==null)a|=dfs(c,h+1,y,v&A[y+h]);return a;}
 for(let y=0;y+m<=P;y++)out.push(dfs(0,0,y,mask));return out;}
 let min=M,where=[],lo=mk(0),lens=P-r-pats[0].length;
 for(let w=0;w<=M;w++){const hi=mk(w+1),pref=[0n],suf=Array(P+1).fill(0n);for(let y=0;y<hi.length;y++)pref.push(pref[y]|hi[y]);for(let y=lo.length-1;y>=0;y--)suf[y]=suf[y+1]|lo[y];
 let T=lo, L=1;while(2*L<=lens){const q=L;T=T.slice(0,T.length-q).map((x,i)=>x|T[i+q]);L*=2;}
 for(let s=0;s<P;s++){let v;if(s>=r){const e=Math.max(0,s-r-pats[0].length+1);v=pref[e]|suf[s+1];}else {const y=s+1;v=T[y]|T[y+lens-L];}
 let c=pop(v);if(c<min){min=c;where=[s,w];}}
 lo=hi;}
 return {P,M,r,N,min,where};}
const p=bad(15); if(p.length!==12 || Array.from({length:6},(_,i)=>bad(i+9).length).some(Boolean)) throw Error('language');
for (const args of [[128,1024,63],[512,2048,255]]) console.log(proof(...args,p));
```

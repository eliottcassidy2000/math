# Two baselines shorten the depth-ten four-switch chart to span 222

The [common-palette minimum](https://github.com/eliottcassidy2000/math/blob/9e1dc6b13fe967b453c8de531b4c45e6bdf47dbb/research/fermat-gilbreath-four-switch-minimum-depth-and-span.md) is 342. Use the same matching at gap pairs starting at 0,2,7,9, but let the first two swaps use (A,A+D), the last two (B,B+D), and join by three fixed gaps (x,y,z). The bridge conditions are
`B=A mod D, x in {A,A+D}, z in {B,B+D}, y in {x-D,x,x+D} with y>0 and |y-z|<=D`.
All entries are positive even integers. Then the first absolute-difference row has only 0 and D for every switch word. Its subsequent evolution is XOR after division by D. The depth-ten apex divided by D equals the Pascal parity on the original gaps after subtracting A and dividing by D (binary signs do not matter). Lucas support is {0,2,8,10}; each of the four swaps toggles one such position. The baseline offset therefore supplies only a common constant and cannot obscure a switch.

Within this bridge class, the exact least **common-wheel** span is 222. The only minimizers are the following two directed charts:

* D=6, A=12, B=24 and bridge (12,18,24). Common phases modulo 30030: 3499,5809,8119,23519,25829,28139.
* Its reversal, D=6, A=24, B=12 and bridge (24,18,12). Phases: 1669,3979,6289,21689,23999,26309.

The sixteen words have apices zero and six by parity. Each chart uses sixteen distinct potential prime positions; primes >=17 cannot make their union inadmissible. In either chart the eight even words and eight odd words give identical joint marginals on any three gap reads. Simultaneous primality is not inferred from the wheel.

## Complete span certificate

The span formula is 4(A+B+D)+x+y+z, so rectangle bounds below cannot omit a chart at span <=222. The finite loop visits 1745 candidates, of which exactly the two above survive the common wheel.
```js
function gaps(A,B,D,x,y,z,w){
 const b=(j)=>w>>j&1;
 return [A+D*b(0),A+D*(1-b(0)),A+D*b(1),A+D*(1-b(1)),x,y,z,
         B+D*b(2),B+D*(1-b(2)),B+D*b(3),B+D*(1-b(3))];
}
let total=0, wins=[];
for(let D=2;4*D<222;D+=2)
for(let A=2;4*(A+D)<222;A+=2)
for(let B=2;4*(A+B+D)<222;B+=2){
 if((B-A)%D)continue;
 for(const x of [A,A+D])for(const z of [B,B+D])
 for(let y=x-D;y<=x+D;y+=D){
  const span=4*(A+B+D)+x+y+z;
  if(y<2||Math.abs(y-z)>D||span>222)continue;
  total++;
  const S=new Set([0]);
  for(let w=0;w<16;w++){let u=0;for(const q of gaps(A,B,D,x,y,z,w))S.add(u+=q);}
  if([2,3,5,7,11,13].every(p=>new Set([...S].map(t=>t%p)).size<p))
    wins.push([span,D,A,B,x,y,z]);
 }
}
if(total!==1745||JSON.stringify(wins)!==JSON.stringify([[222,6,12,24,12,18,24],[222,6,24,12,24,18,12]]))throw Error([total,wins]);
```

## Progression scan

No single mask was found with start in [10^7,1.5*10^11] in the twelve displayed chart/phase combinations. This is a finite search result for the minimum-span charts only; it is not a count on other phases, wider ramps, or the leading Gilbreath wall.

```js
const notify=console.log;
const scan=(function scan(phase,A,B,x,y,z,low,high){const D=6,M=30030;
function off(w){let g=[A+(w&1?D:0),A+(w&1?0:D),A+(w&2?D:0),A+(w&2?0:D),x,y,z,B+(w&4?D:0),B+(w&4?0:D),B+(w&8?D:0),B+(w&8?0:D)], a=[0];for(let q of g)a.push(a.at(-1)+q);return a;}
const main=off(0), vs=[1,2,4,8].map(b=>off(b).find(v=>!main.includes(v))), opts=[1,3,8,10].flatMap((j,i)=>[main[j],vs[i]]), fixed=main.filter(v=>!opts.includes(v)), offs=[...fixed,...opts];
if(fixed.length!==8||offs.length!==16)throw Error(JSON.stringify({main,opts,fixed}));
const P=[];const s=new Uint8Array(16001);for(let i=2;i<s.length;i++)if(!s[i]){P.push(i);for(let j=i*i;j<s.length;j+=i)s[j]=1;}
function pow(x,e,n){let v=1n;while(e){if(e&1n)v=v*x%n;x=x*x%n;e>>=1n}return v;}
function prime(n){if(n<2)return false;for(let p of [2,3,5,7,11,13,17,19,23,29,31,37])if(n%p===0)return n===p;let N=BigInt(n),d=N-1n,j=0;while(!(d&1n)){d>>=1n;j++}for(let a of [2n,3n,5n,7n,11n,13n,17n]){let x=pow(a,d,N);if(x===1n||x===N-1n)continue;let ok=false;for(let k=1;k<j;k++){x=x*x%N;if(x===N-1n){ok=true;break}}if(!ok)return false;}return true;}
const rows=P.filter(p=>p>13).map(p=>{let r=p,newr=M%p,a=0,b=1;while(newr){let q=Math.floor(r/newr);[r,newr]=[newr,r-q*newr];[a,b]=[b,a-q*b];}return [p,offs.map(x=>((-(phase+x)*a%p)+p)%p)];});
const ans={};let stop=Math.floor((high-phase)/M);
for(let k=Math.ceil((low-phase)/M);k<=stop;k+=262144){const N=Math.min(262144,stop-k+1), F=new Uint16Array(N);
for(const[p,R] of rows){const z=k%p;for(let h=0;h<16;h++){let t=R[h]-z;if(t<0)t+=p;for(;t<N;t+=p)F[t]|=1<<h;}}
for(let i=0;i<N;i++){let f=F[i];if((f&255)||((f>>8&3)===3)||((f>>10&3)===3)||((f>>12&3)===3)||((f>>14&3)===3))continue;
let n=phase+M*(k+i),w=0,ok=true;for(let h=0;h<4;h++){let j=8+2*h,a=!(f&(1<<j))&&prime(n+offs[j]),b=!(f&(1<<(j+1)))&&prime(n+offs[j+1]);if(a===b){ok=false;break;}if(b)w|=1<<h;}
if(!ok||ans[w]||fixed.some(t=>!prime(n+t)))continue;
for(let t=2;t<222;t+=2)if(!offs.includes(t)&&prime(n+t)){ok=false;break;}
if(ok){ans[w]=n;notify(JSON.stringify([phase,w,n]));}
}}
return ans;});
for(const [A,B,x,y,z,phases] of [[12,24,12,18,24,[3499,5809,8119,23519,25829,28139]],[24,12,24,18,12,[1669,3979,6289,21689,23999,26309]]])
 for(const r of phases) console.log(r,scan(r,A,B,x,y,z,1e7,150e9));
```
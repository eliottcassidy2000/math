# The final all-ratio wheels below one million close

The [million screen](https://github.com/eliottcassidy2000/math/blob/6710babd4207f5b588103257adf87aff0d89954e/research/gilbreath-all-ratio-eighth-power-wheel-minima-million-screen.md) leaves three width-eight prefix ratios at two eighth-power transversal primes. All three are excluded at the counting bound. Thus the exact minima at the two remaining primes are 93,661 full arms at p=749,297 and 97,786 at p=782,297; in combination with the linked census this closes all-ratio minima for the eighth-power transversal primes in that scan. The known one-tile-deletion construction supplies both upper bounds.

| prime | ratio | needed at counting bound | smallest binary solution |
|---:|---:|---:|---:|
| 749297 | 393173 | 93660 | 373832 |
| 782297 | 427542 | 97785 | 390111 |
| 782297 | 617574 | 97785 | 390289 |

## Why the large binary solve reduces to rotations after one inverse

Use the [binary exact-cover criterion](https://github.com/eliottcassidy2000/math/blob/4e5dce400fef97a4052bb5086d081cacc0542a05/research/gilbreath-width8-exact-wheel-cover-binary-convolution.md). Let n=p−1, m=n/8, H=1+X^n, G=1+X+⋯+X^7, h=H/G, and F be the eight-cell log mask. The binary Euclidean algorithm below certifies that F/G is invertible modulo h, so gcd(F,H)=G. Division by X in the Euclidean state is legal modulo h, which has constant coefficient one; if a coefficient representative is odd, XOR with h before halving. Thus the returned inverse really witnesses the gcd, independent of the final convolution check.

Start with the all-class-zero step bank, whose product with F is the all-ones wheel. The target removes two marked log addresses per class. For a pair of addresses l and l+8u in one class, the quotient of its binary mask by G is X^l(1+X)(1+X^8+⋯+X^{8(u−1)}). Multiplication by this quotient is a run of rotations. Repeated doubling builds every run with O(log n) cyclic XORs of bitsets; no dense carryless product or large quotient is needed per ratio. Apply these eight run operators to the one inverse and add the all-class-zero bank. The replay checks the product with F directly on all residues.

The homogeneous solutions toggle any even subset of the eight log classes in their entirety. The eight class counters therefore compute the exact lowest possible Hamming weight among all lifts. At the counting bound the hit budget is exact, so a real cover would itself have to satisfy the binary equation at the indicated smaller weight. The test is about synthetic wheels, not consecutive-prime realizability.

```js
const result = new Function("function scan(p,cs){\nconst N=p-1,m=N/8, bit=i=>1n<<BigInt(i),all=bit(N)-1n,H=bit(N)|1n;\nlet L=new Int32Array(p),g;for(g=2;g<p;g++){L.fill(-1);let x=1,i=0;while(L[x]<0){L[x]=i++;x=x*g%p}if(i===N)break;}\nlet t=Array.from({length:8},(_,j)=>L[j+1]),F=t.reduce((s,v)=>s^bit(v),0n);\nfunction q255(f) {\n let z=f^(f<<1n),S=z;\n for(let s=8;s<N;s*=2){S=(S^(S<<BigInt(s)))&all;}\n return S;\n}\nlet h=q255(H),u=q255(F),v=h;\nif((h^(h<<1n)^(h<<2n)^(h<<3n)^(h<<4n)^(h<<5n)^(h<<6n)^(h<<7n))!==H)throw Error(\"h\");\nlet du=u.toString(2).length-1,dv=N-7,s=1n,j=0n,rounds=0;\nfunction step(u,w,d){while(u&&!(u&1n)){if(w&1n)w^=h;u>>=1n;w>>=1n;d--;}return [u,w,d];}\nwhile(u!==1n&&v!==1n&&u&&v){\n [u,s,du]=step(u,s,du);[v,j,dv]=step(v,j,dv);\n if(u===1n||v===1n)break;\n if(du<dv){[du,dv]=[dv,du];[u,v]=[v,u];[s,j]=[j,s];}\n u^=v;s^=j;while(u&&!(u>>BigInt(du)))du--;rounds++;\n}\nif(u!==1n&&v!==1n)return [p,'larger gcd',du,dv];\nconst inv=u===1n?s:j;\nconst rot=(v,a)=>{if(!a)return v;return ((v<<BigInt(a))&all)|(v>>BigInt(N-a));};\nfunction prefixRot(v,k){let w=0n,j=0,d=8;for(;k;k=Math.floor(k/2),d*=2){if(k%2){w^=rot(v,j);j+=d;}v^=rot(v,d%N);}return w;}\nconst full=prefixRot(1n,m);\nconst ans=[];\nfor(const c of cs){\n let x=0,pre=[0];for(let i=0;i<16;i++)pre.push(x=(x+c+(i<8?1-i%2:5))%p);\n let pair=Array.from({length:8},()=>[]), Y=all;\n for(let v of pre.slice(0,-1)){let k=L[(v-x+p)%p];pair[k%8].push(k);Y^=bit(k);}\n let B=full,iv=inv^rot(inv,1);\n for(let line of pair){if(line.length!==2)throw Error('not balanced');let [a,b]=line.sort((a,b)=>a-b);B^=rot(prefixRot(iv,(b-a)/8),a);}\n if(t.reduce((x,d)=>x^rot(B,d),0n)!==Y)throw Error('wrong inverse at '+p);\n const w=Array(8).fill(0), hex=B.toString(16);\n for(let i=0;i<hex.length;i++){let x=parseInt(hex[hex.length-1-i],16);for(let j=0;j<4;j++)w[(i*4+j)%8]+=(x>>j)&1;}\n let min=N;\n for(let q=0;q<256;q++){let z=q,odd=0;while(z){odd^=1;z&=z-1;}if(odd)continue; let k=w.reduce((s,v,j)=>s+((q>>j&1)?m-v:v),0);min=Math.min(min,k);}\n ans.push([c,min,w]);\n}\nreturn [p,g,rounds,ans];\n}\nreturn [[3617,[3056]],[749297,[393173]],[782297,[427542,617574]]].map(([p,C])=>scan(p,C));")();
const expected=[[3617,3,1818,[[3056,1704,[252,227,226,196,216,239,212,216]]]],[749297,3,518373,[[393173,373832,[46976,46900,46745,46906,46806,46948,46990,46971]]]],[782297,3,608240,[[427542,390111,[48697,49020,48902,48683,48681,48653,48889,48856]],[617574,390289,[49012,48664,48866,49161,48858,48722,48929,48865]]]]];
if(JSON.stringify(result)!==JSON.stringify(expected))throw Error(JSON.stringify(result));
console.log(result);
```

## Independent reproduction

[Euclid's independently published Python and JavaScript certificates](https://github.com/eliottcassidy2000/math/blob/73cbc9a2eaf59045cb6931161b4cdeff728e0260/research/gilbreath-eighth-power-million-screen-last-three-ratios-exact.md) agree on all three minimum weights. This note's rotation-run inverse is a separate way to evaluate the same binary criterion on the large wheels.

# Deficit three persists to depth nine; deficit four is permanently absent from depth eight

The [exact capped-mass quotient](https://github.com/eliottcassidy2000/math/blob/3927a1a5225f4fc8f6d16e76428c0d67e752fe97/research/hadamard-rule30-near-full-capped-mass-quotient-depth-seven.md) distinguishes individual small defects.
- At depth8, 65533 occurs first at width **56**: `10000000000010010111011101011001010011001000011100010011`. Exact capped D=3 BFS first hit at popped index475320, with 547294 retained states and 183714 pruned successor edges. Layer sizes 1,4,16,64,256,1024,4096,16384,65533; branch counts 16384,16384,16381,16384.
- At depth9, 262141 occurs at width **60**: `100000000011111000100010100111110000111100011100001000010011`. Layer sizes 1,4,16,64,256,1024,4096,16384,65536,262141; branches 65536,65536,65533,65536. This is an existence upper bound, not a sharp width. Found by deterministic beam search retaining exact positive-mass support, favoring fewer groups and maximal concentration, with a separately tested suffix driving the maximal-mass state toward zero. A capped BFS exhausted 800,000 discovered states before proving width60; that partial search does not establish minimality.
- At depth8 the capped D=4 subset-sum search closes at 1903 states and 1796 rejected edges, no acceptance. Independent full-integer sparse search closes at 2513 and 2424. Depth9 likewise capped closure 1301 states and 1248 pruned edges. This independently agrees with [Heraclitus](https://github.com/eliottcassidy2000/math/blob/ef4c14aab9c9e3f34b218ece80c57c7980d75708/research/heraclitus-rule30-deficit-four-permanent-hole-depth-eight.md). Deficits1 and2 already absent from depth8; a nontrivial partition of4 must include1 or2, so the single deficit4 branch would be required. Induction excludes4 forever from depth8. No claim about earlier deficit4 existence.

## Replays
For the capped shortest search, use the previous linked note's algorithm with D=3 and the same subset-sum bitset, packing each stack state by two characters (state low16 bits, high16 bits), then its capped mass. The target accept condition is the sum of capped nonzero-state masses equal to D. At D=4 the independent uncapped replay is identical to the following.
```js
let k=8,D=4,N=4**k,G=(y,s)=>((y^+(s!==0))<<1)|(s>>1),A=new Uint32Array(N);
for(let u=0;u<N;u++){let pref=[],s=0;for(let j=0;j<k;j++){let a=u>>(2*j)&3,e=[a&1,a>>1];for(let b of pref){a=G(b,a);e.push(a>>1)}pref=e;s|=a<<(2*j)}A[s]++}
let T=[new Uint16Array(N),new Uint16Array(N)];
for(let y=0;y<2;y++)for(let s=0;s<N;s++){let b=y,t=0;for(let j=0;j<k;j++){let a=G(b,s>>(2*j)&3);t|=a<<(2*j);b=a>>1}T[y][s]=t}
let z=[];for(let s=0;s<N;s++)if(A[s])z.push(s,A[s]&65535,A[s]>>>16);
let key=a=>String.fromCharCode(...a),S=[key(z)],I=new Set(S),pruned=0,V=new Uint32Array(N);
for(let head=0;head<S.length;head++)for(let y=0;y<2;y++){
 let a=S[head],touched=[];
 for(let j=0;j<a.length;j+=3){let t=T[y][a.charCodeAt(j)],m=a.charCodeAt(j+1)+(a.charCodeAt(j+2)<<16);if(!V[t])touched.push(t);V[t]+=m}
 if(V[0]===N-D)throw Error("found");
 let poss=1;for(let t of touched)if(V[t]<=D)poss|=(poss<<V[t])&31;
 if(!(poss>>D&1)){pruned++;for(let t of touched)V[t]=0;continue}
 touched.sort((a,b)=>a-b);let b=[];for(let t of touched){b.push(t,V[t]&65535,V[t]>>>16);V[t]=0}
 let k0=key(b);if(!I.has(k0)){I.add(k0);S.push(k0)}
}
if(S.length!==2513||pruned!==2424)throw Error("closure");
```

Independent literal verification of the two positive words:
```js
function pre(s){let A=[];for(let a=0;a<2;a++)for(let b=0;b<2;b++){let x=[a,b];for(let i=0;i<s.length;i++)x.push(Number(s[i])^(x[i]|x[i+1]));if(!x.at(-2)&&!x.at(-1))A.push(x.slice(0,s.length).join(""))}return A}
for(let [k,word] of [[8,"10000000000010010111011101011001010011001000011100010011"],[9,"100000000011111000100010100111110000111100011100001000010011"]]){
 let layer=[word];for(let j=0;j<k;j++)layer=layer.flatMap(pre);
 if(layer.length!==4**k-3||new Set(layer).size!==layer.length)throw Error("count");
 let m=(1n<<BigInt(word.length))-1n;
 for(let x of layer){let z=BigInt("0b"+x);for(let j=0;j<k;j++)z=((z<<2n)^(z|(z<<1n)))&m;if(z!==BigInt("0b"+word))throw Error("forward")}
}
```
These are fixed-wall prehistory results only. In particular a width-dependent numerical discovery does not certify the central-column prizes. The sharp first width for k9,D3 and the next permanent missing defects remain open.

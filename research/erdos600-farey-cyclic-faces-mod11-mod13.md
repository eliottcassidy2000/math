# Sharp cyclic-face bounds on Farey maps modulo 11 and 13

The [cyclic-face obstruction](https://github.com/eliottcassidy2000/math/commit/37cc48a9b041b9c4a67e5511c1b05e14b2ece3d1) gives the upper bound F−V/2 for odd-prime Farey maps: every odd vertex link needs a monochromatic dual edge and each such edge meets two links. The following dual colorings reach it also at p=11 and p=13. Hence the exact maxima are **190 of 220** and **322 of 364**. This is still the fixed-host analogue, not a bound for all book-two graphs in Erdős #600.

The 30 and 42 bad edges, respectively, form a matching in the dual as well: otherwise flipping a face touching at least two bad edges would improve the cut and contradict the upper bound. In the primal they are a perfect matching by equality in the vertex-link lower bound.

```js
function farey(p){const mod=x=>(x%p+p)%p,V=[];for(let a=0;a<p;a++)for(let b=0;b<p;b++)if(a*p+b>0&&a*p+b<mod(-a)*p+mod(-b))V.push([a,b]);const edge=(i,j)=>{const [a,b]=V[i],[c,d]=V[j];return [1,p-1].includes(mod(a*d-b*c))};const T=[],E=new Map;for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++)if(edge(i,j))for(let k=j+1;k<V.length;k++)if(edge(i,k)&&edge(j,k)){let a=T.length;T.push([i,j,k]);for(const e of [[i,j],[i,k],[j,k]]){const z=e.join();if(!E.has(z))E.set(z,[]);E.get(z).push(a)}}const D=T.map(()=>[]);for(let [a,b] of E.values()){D[a].push(b);D[b].push(a)}return [V,T,D]}
for(const [p,w] of [[11,"1001010101110100011001100101011101001001001110101101010010011001111001101001100110011001001101101010110100111001110101000011010101100110100111011110001101000001110010110110011100000111010011001010100100001110111100010000"],[13,"1001010101011011010011000101010111110000110100110110010110000111001010101001010111001100111001100100011100110111001100100101001101100011001011001100111001001100110011001110110011000110010010110011001001100110100001011000011110100101101110001100001101000011001101001101000101100101101101010010110010110101011110110110010001011000111010111010101010100111010100000111"]]){
 const [V,T,D]=farey(p);
 if(w.length!==T.length||D.some(a=>a.length!==3))throw Error('host');
 const bad=D.map((a,i)=>a.filter(j=>w[i]===w[j]).length);
 if(bad.some(n=>n>1)||bad.reduce((a,b)=>a+b,0)!==V.length)throw Error('cut');
}
```

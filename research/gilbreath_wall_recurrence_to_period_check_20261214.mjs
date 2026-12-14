let s=137;const R=n=>((s=(Math.imul(s,1664525)+1013904223)>>>0)>>>8)%n;let tests=0;
for(let j=0;j<1500;j++){
const r=1+R(7),C=(1<<r)|R(1<<r),L=1+R(16),Q=2**Math.ceil(Math.log2(L));
let g=0,v=1;for(let i=0;i<=r;i++){if(C>>i&1)g^=v;v^=v<<1;}
let h=0;while(!(g&1)){h++;g>>=1;}
let M=1;if(g>1){let x=2;while(true){if(x>=2**(g.toString(2).length-1))x^=g;if(x===1)break;x<<=1;M++;}}
const P=2*Q*M,U=P+L+32,w=Array.from({length:U+1},()=>R(2));
for(let i=L;i+r<=U;i++){let z=0;for(let j=0;j<r;j++)if(C>>j&1)z^=w[i+j];w[i+r]=z;}
for(let j=1;j<=U;j*=2)for(let i=0;i<=U;i++)if(i&j)w[i]^=w[i^j];
for(let i=h;i+P<=U;i++){if(w[i]!==w[i+P])throw Error([C,L,Q,M,h,i]);tests++;}
}
console.log(tests);
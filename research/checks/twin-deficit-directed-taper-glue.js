// BigInt replay of the glued derivative on monomial log profiles.
const pw=(base,k)=>k>=0?[base**BigInt(k),1n]:[1n,base**BigInt(-k)];
let cases=0;
for(let b=2n;b<=64n;b++)for(let k=-24;k<=24;k++){
  const [p,q]=pw(b,k-1);
  // (1-D)P = 1-b^(k-1); b^-1 (1+D)Qshift = b^(k-1)-b^-2.
  const s=(q-p)*b*b+(p*b*b-q);
  if(s!==q*(b*b-1n))throw Error("determinant");
  cases++;
}
console.log(cases+" exact weighted-endpoint identities");

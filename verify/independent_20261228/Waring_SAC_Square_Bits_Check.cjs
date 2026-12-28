// From the two JavaScript appendices of Waring_SAC_Square_Bits_20261228.md.
// Both return values are printed for non-interactive runs.
// ES2020. All powers, floors, endpoints and counts use exact integers.
function verifySquareRecords() {
  const test = b => { if (!b) throw Error("check failed"); };
  const two = i => 1n << BigInt(i);
  const three = i => 3n ** BigInt(i);
  const mod = (x, m) => (x % m + m) % m;
  const bits = x => x.toString(2).length;
  const ceil = (a, b) => (a + b - 1n) / b;
  const cases = [], nset = [80,400,800,1200,1800,2400,3100,3600,4100,4600,5000];
  let records = 0, pairs = 0, slabs = 0, readings = 0, sieved = 0;
  for (const n of nset) {
    const Q = two(n), H = three(n), Y = ceil(H,Q), A = Q*Y-H;
    const T = Math.ceil(n/10), h = Math.floor(n/20);
    let L = 0, t = three(n-T);
    while (t < two(2*(n-T))) { t *= 3n; ++L; }
    const K = T+L, D = two(h)*three(K);
    const R = bits(2n*H*H/(Q**3n))-1;
    const b = a => Y*Y-ceil((Q*Y-a)**2n,Q*Q);
    const score = a => (2n*H*a+a*(2n*A-a))/(Q*Q);
    test(b(A) === score(A));
    const a0 = A%D, data = [];
    for (let a = a0; a*Q < H; a += D) {
      const z = b(a);
      test(z === score(a) && z < two(R+2));
      test((Q*Y-a)%three(K) === 0n && (a+H)%two(h) === 0n);
      test((a*(2n*A-a))**2n < (2n*H)**2n);
      data.push([a,z]);
      ++records;
    }
    test(data.some(([a]) => a === A) === (A*Q < H));
    // One to three disjoint intervals. Include very short and zero gaps.
    const masks = [[[0,2]],[[R-4,R]],[[0,2],[2,4]],
                   [[1,3],[4,6],[R-3,R]],[[0,1],[5,7],[R-4,R-2]]];
    for (const windows of masks) {
      const extract = (z,i,j) => (z>>BigInt(i))%(two(j-i));
      let last = null;
      for (const [a,z] of data) {
        const p = windows[0][0], top = R+2;
        let U=0n, v=0n, product=two(p), w=0;
        for (let i=0; i<windows.length; ++i) {
          const [l,r]=windows[i], next = windows[i+1]?.[0] ?? top;
          U += two(l)*extract(z,l,r);
          v += two(r)*extract(z,r,next);
          product *= two(next-r);
          w += r-l;
        }
        test(U+v+z%two(p) === z && product === two(top-w));
        if (last && last[0] === U) {
          const diff = 2n*H*(a-last[1])-(v-last[2])*Q*Q;
          test(diff**2n < ((two(p)+2n)*Q*Q)**2n);
          ++pairs;
        }
        last = [U,a,v];
        ++readings;
      }
    }
    // Effective one-block bound, including restricted arithmetic classes.
    for (const size of [1,2,4]) for (const m of [1n,3n,7n]) {
      const p=R-size, counts=Array(2**size).fill(0n);
      for (let k=0;k<data.length;k++) {
        if (BigInt(k)%m === m-1n && data[k][1] < two(R)) {
          ++counts[Number(data[k][1]/two(p))];
        }
      }
      for (const num of counts) {
        const den=2n*H*D*m;
        const diff=num*den-two(p)*Q*Q;
        test(diff**2n <= (den+4n*H)**2n);
        ++slabs;
      }
    }
    // Forbidden residues for both prime windows, using integer endpoints.
    for (let p=5;p*1000<=648*n;++p) {
      const i = p*1000>326*n ? 1 : (p*1000>218*n && p*1000<=315*n ? 2 : 0);
      if (!i) continue;
      let prime=true;
      for (let j=2;j*j<=p;++j) if (p%j===0) { prime=false; break; }
      if (!prime) continue;
      const P=BigInt(p), r=three(2*i);
      for (const [a] of data.slice(0,4)) {
        const X=Q*Y-a;
        test(mod(a+H/r,P)===0n ? (r*a+H)%P===0n : (r*a+H)%P!==0n);
        test(((a+X/r)%P===0n) === (((r-1n)*a+Q*Y)%P===0n));
        ++sieved;
      }
    }
    cases.push([n,data.length]);
  }
  return {cases,records,readings,pairs,slabs,sieved};
}
console.log(verifySquareRecords());

// Check the gap-refinement step on every short binary mask.
function verifyRefinement() {
  let shapes=0, partitions=0;
  for (let P=3;P<=12;P++) for (let mask=1;mask<2**P;mask++) {
    // Use low-to-high strings. A "1" is already fixed.
    const s=mask.toString(2).padStart(P,"0").split("").reverse().join("");
    for (let g=1;g<=3;g++) {
      let base=s.replace(/0+/g,(z,i)=>i>0 && z.length<g ? "1".repeat(z.length) : z);
      const free=(base.match(/0/g)||[]).length;
      const runs=[...base.matchAll(/0+/g)];
      const cost=runs.filter(m=>m.index>0).length*g;
      if (cost>free) throw Error("gap");
      ++shapes;
      for(let goal=cost;goal<=free;++goal) {
        let drop=free-goal;
        let refined=base.replace(/0+/g,(z,i)=>{
          const take=Math.min(drop,z.length-(i===0 ? 0:g));
          drop-=take;
          const filled="1".repeat(take), left="0".repeat(z.length-take);
          return i===0 ? left+filled : filled+left;
        });
        if (drop!==0 || (refined.match(/0/g)||[]).length!==goal)
          throw Error("total");
        for (const z of refined.matchAll(/0+/g))
          if (z.index>0 && z[0].length<g) throw Error("short");
        ++partitions;
      }
    }
  }
  return {shapes,partitions};
}
console.log(verifyRefinement());

// Test driver for chunya-core.js. Usage:
//   node core_cli.cjs <tables.json> file <path> [bonds]    parse a file, build each frame's scene -> JSON
//                                                          (bonds: user bond types as JSON, {"A|B": d})
//   node core_cli.cjs <tables.json> neighbors <frame.json>  {xyz, cell, periodic, cutoff} -> [[i, j, d]]
//   node core_cli.cjs <tables.json> hull <points.json>      convex hull summary
//   node core_cli.cjs <tables.json> summary <file|frame.json> structure summary (lattice, symmetry)
//   node core_cli.cjs <tables.json> channels <file>        channels of a volumetric file
//   node core_cli.cjs <tables.json> names <file>           frame names
//   node core_cli.cjs <tables.json> export <file> <cif|poscar|xyz|trajectory> structure or trajectory export
const fs = require("fs"), path = require("path");
const C = require(path.join(__dirname, "../../src/chunya/static/chunya-core.js"));
const read = f => { if (!C.isBinary(f)) return fs.readFileSync(f, "utf8"); const b = fs.readFileSync(f); return b.buffer.slice(b.byteOffset, b.byteOffset + b.length); };
const [tablesFile, cmd, arg, extra] = process.argv.slice(2);
C.setTables(JSON.parse(fs.readFileSync(tablesFile, "utf8")));
let res;
if (cmd === "file") {
  const out = C.parseFile(arg, read(arg));
  res = {kind: out.kind, frames: out.frames.map(f => {
    const s = C.scene(f, null, extra ? JSON.parse(extra) : undefined);
    return {symbols: f.symbols, xyz: f.xyz, cell: f.cell, periodic: f.periodic, data: f.data, warning: f.warning || null,
            bonds: s.bonds, nimages: s.images.length,
            polyhedra: s.polyhedra.map(p => ({idx: p.idx, elem: p.elem, cn: p.ligands.length, d: p.ligands.map(l => l.d),
                                              volume: p.volume, nedges: p.edges.length, nfaces: p.faces.length / 3}))};
  })};
  if (extra) res.types = C.bondTypes(out.frames[0].symbols, JSON.parse(extra));
  if (out.volume) res.volume = {n: out.volume.n, values: Array.from(out.volume.values), cell: out.volume.cell};
} else if (cmd === "neighbors") {
  const f = JSON.parse(read(arg));
  res = C.neighbors(f, f.cutoff).map(nb => [nb.i, nb.j, nb.d]);
} else if (cmd === "hull") {
  const h = C.hull(JSON.parse(read(arg)));
  res = h && {volume: h.volume, nfaces: h.faces.length / 3, nedges: h.edges.length};
} else if (cmd === "summary") {  // a file or {symbols, xyz, cell, periodic} JSON -> summary of each frame
  const frames = arg.endsWith(".json") ? [JSON.parse(read(arg))] : C.parseFile(arg, read(arg)).frames;
  res = frames.map(f => C.summary(f));
} else if (cmd === "channels") {  // every channel of a volumetric file (up and down derived)
  const v = C.parseFile(arg, read(arg)).volume, list = C.channelList(v.channels);
  res = {channels: list}; list.forEach(c => { res[c] = Array.from(C.channelValues(v.channels, c)); });
} else if (cmd === "names") {  // frame names (energies of OUTCAR steps)
  res = C.parseFile(arg, read(arg)).frames.map(f => ({name: f.name, energy: f.energy ?? null, free_energy: f.free_energy ?? null}));
} else if (cmd === "export") {
  const {frames} = C.parseFile(arg, read(arg));
  res = extra === "trajectory" ? frames.map(C.writeTrajectoryFrame).join("")
    : {cif: C.writeCif, poscar: C.writePoscar, xyz: C.writeXyz}[extra](frames[0], "test");
} else throw new Error(`unknown command ${cmd}`);
process.stdout.write(JSON.stringify(res));

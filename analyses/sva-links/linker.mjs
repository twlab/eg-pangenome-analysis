// Exercise EG3's original linker with precomputed graph keys and native scores.
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { readFileSync } from "node:fs";
import { stripTypeScriptTypes } from "node:module";
import { join } from "node:path";

const source = readFileSync(join(process.argv[2],
  "eg-browser/src/components/pangenome/plot/linkedCpGs.ts"));
assert.equal(createHash("sha256").update(source).digest("hex"),
  "4c029fbfbfdf11cf393ab337b76927a13ae717f62c1ce41bb4bcc6327263a332",
  "Expected unmodified linkedCpGs.ts from EG3 48157de");
const js = stripTypeScriptTypes(source.toString("utf8"));
const eg = await import("data:text/javascript;base64," + Buffer.from(js).toString("base64"));
const { keys, profiles, digest } = JSON.parse(readFileSync(0, "utf8"));

const lanes = new Map();
for (const arm of ["A", "B"]) {
  for (const [name, { start, values }] of Object.entries(profiles[arm])) {
    const native = new Map(), scores = new Map(), sites = [];
    for (const [offset, key] of Object.entries(keys[arm])) {
      const c = start + Number(offset);
      native.set(c, key);
      scores.set(c, values[offset]);
      sites.push({ c, kind: "native" });
    }
    const range = { start, end: start + (arm === "A" ? 1580 : 1620) };
    lanes.set(name, eg.indexCpGs({ sites, range, reverse: false }, range, native, scores));
  }
}

function binary(value) {
  if (value === undefined) return "";
  const bytes = Buffer.alloc(8);
  bytes.writeDoubleBE(value);
  return bytes.toString("hex");
}

const results = createHash("sha256");
function inspect(order, names) {
  const rows = names.map(n => lanes.get(n));
  for (const row of [0, 1]) {
    for (const [index, from] of rows[row].data.entries()) {
      const pin = eg.pinCpG(rows, { row, index });
      const cursor = eg.resolveCpG(rows, pin);
      assert(cursor.row === row && cursor.index === index && pin.key === from.key);
      const indices = eg.linkedIndices(rows, cursor);
      assert.equal(indices[row], index);
      const calls = indices.map((i, k) => i === undefined ? undefined : rows[k].data[i]);
      const to = calls[1 - row];
      const delta = eg.methylationDifference(calls[0]?.score, calls[1]?.score);
      results.update([order, order[row], names[row], names[1-row],
        from.site.c + 1, from.key, binary(from.score), to ? to.site.c + 1 : "",
        to?.key, binary(to?.score), delta].join("\t") + "\n");
    }
  }
}

for (const a of Object.keys(profiles.A)) {
  for (const b of Object.keys(profiles.B)) {
    inspect("AB", [a, b]);
    inspect("BA", [b, a]);
  }
}
assert.equal(results.digest("hex"), digest, "EG3 linker differs from archived readouts");
console.log("EG3 linker matched the entire ordered readout digest.");

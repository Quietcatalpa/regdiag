// Run after building examples/browser for the JS release target.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';

const root = new URL('../', import.meta.url);
const read = path => readFileSync(new URL(path, root), 'utf8').replaceAll('\r\n', '\n');
const fixture = file => read('examples/quickstart/' + file);
const args = fixture('request.txt').trim().split(/\s+/);
const expected = fixture('expected_output.txt');
const data = fixture('wage.csv');

const js = read('_build/js/release/build/examples/browser/browser.js');
const {runDemo} = await import('data:text/javascript;base64,' + Buffer.from(js).toString('base64'));
const solve = (argv, text = data) => runDemo(argv.join('\n'), text).replace(/\n*$/, '\n');
assert.equal(solve(args), expected);
assert.equal(solve(args, data.replaceAll('\n', '\r\n')), expected);
assert.match(solve(args, 'invalid'), /^error:/);
console.log('PASS  JS entry point, CRLF input and malformed data');

const robust = JSON.parse(solve([...args, '--json']));
const plain = JSON.parse(solve([...args.slice(0, -2), '--json']));
assert.equal(robust.nobs, 29);
assert.equal(robust.covariance, 'HC3');
assert.equal(robust.coefficients[1].name, 'educ');
assert.deepEqual(robust.coefficients.map(x => x.coef), plain.coefficients.map(x => x.coef));
assert.notEqual(robust.coefficients[1].std_err, plain.coefficients[1].std_err);
assert.ok(Math.abs(robust.coefficients[1].std_err - 0.2040138287535565) < 1e-10);
const more = JSON.parse(solve([...args, '--json'], data.replace('NA,15,32', '6.00,15,32')));
assert.equal(more.nobs, 30);
console.log('PASS  HC3 changes inference, complete cases follow input');

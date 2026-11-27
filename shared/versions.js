/* One place for every version number. Bump a tool's number when you change that tool, and "site" when you change the home page.
   Keys match the folder names. Site and Shape are at 0.4.0 (beta); Draw, Dock and NMR are unchanged at 0.3.3. */
window.CP_VERSIONS = {
  site: '0.4.0',
  'draw': '0.3.3',
  'dock': '0.3.3',
  'nmr': '0.3.3',
  'shape': '0.4.0'
};
/* Display text: a number such as "0.2.1" is shown as "v0.2.1". */
window.cpVer = function (v) { return /^\d/.test(v) ? 'v' + v : v; };

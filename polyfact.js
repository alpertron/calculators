/*
    This file is part of Alpertron Calculators.

    Copyright 2015 Dario Alejandro Alpern

    Alpertron Calculators is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    Alpertron Calculators is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with Alpertron Calculators.  If not, see <http://www.gnu.org/licenses/>.
*/
/* global callWorker */
/* global changeInputmode */
/* global clickFormLink */
/* global endCalculation */
/* global endWorker */
/* global formSend */
/* global get */
/* global getCalculatorCode */
/* global getConfig */
/* global hide */
/* global registerServiceWorker */
/* global setStorage */
/* global show */
/** @define {number} */ const android = 0;   // Use with Closure compiler.
let busy = false;
let workerParam;
let verboseValue;
let prettyValue;
let CunninghamValue;
let hexValue;
let digits;
let config;
let fileContents = 0;

function enableButtons(enable)
{
  get("eval").disabled = enable;
  get("factor").disabled = enable;
  get("steps").disabled = enable;
  get("stop").disabled = !enable;
}

function fromWorker(e)
{
  // First character of e is:
  // "1" for intermediate text,
  // "2" for end of calculation,
  let firstChar = e.substring(0, 1);
  if ((android === 0) && ((firstChar === "M") || (firstChar === "N")))
  {    // User entered a number. Load calculator to process it.
    window.sessionStorage.setItem((firstChar === "M"? "F": "E"),
      get("poly").value);
    window.location.replace(get("ecm").textContent);
    return;
  }
  let result = get("result");
  result.innerHTML = e.substring(1);
  if (e.substring(0, 1) === "2")
  {   // First character passed from web worker is "2".
    enableButtons(false);
    busy = false;
    result.setAttribute("aria-live", "polite");
    endCalculation();
  }
  else if (!busy)
  {
    busy = true;
    result.setAttribute("aria-live", "off");
  }
}

function comingFromWorker(e)
{
  fromWorker(e.data);
}

function dowork(n)
{
  let app = n + (get("out").value.codePointAt(0)-48)*8 +
                 ((config.codePointAt(4)-48) * 32) +
                 ((config.codePointAt(6)-48) * 256);
  let res = get("result");
  let polyText = get("poly").value;
  let modText = get("mod").value;
  hide("help");
  show("result");
  if (polyText === "")
  {
    res.innerHTML = get("missingPoly").innerHTML;
    return;
  }
  if (modText === "")
  {
    res.innerHTML = get("missingMod").innerHTML;
    return;
  }
  enableButtons(true);
  res.innerHTML = get("factoring").innerHTML;
  let param = digits + "," + app + "," + modText + String.fromCodePoint(0) + polyText +
  String.fromCodePoint(0);
  if (!fileContents)
  {
    workerParam = param;
  }
  else
  {
    callWorker(param);
  }
}

function getCalcURLs()
{
  return [addLangToFilename("polfactW0000.wasm"),
          "polfact.webmanifest", "factpol.webmanifest", "polfact-icon-1x.png",
          "polfact-icon-2x.png", "polfact-icon-4x.png", "polfact-icon-180px.png",
          "polfact-icon-512px.png", "favicon.ico"];
}

function getFormSendValue()
{
  get("userdata").value = get("poly").value + " (mod " + get("mod").value + ")";
}

function saveConfig()
{
  config = "1" +   // Batch mode
           verboseValue +
           prettyValue +
           CunninghamValue +
           (get("hex").checked? "1" : "0") +
           config.charAt(5) +
           get("sep").selectedIndex;
  digits = get("digits").value.trim();
  setStorage("ecmConfig", digits+","+config);
  changeInputmode(true);
}

function popstate(event)
{
  if (get("feedback").style.display === "block" ||
      get("sentOK").style.display === "block" ||
      get("notSent").style.display === "block")
  {        // End feedback.
    show("main");
    hide("feedback");
    hide("sentOK");
    hide("notSent");
    get("poly").focus();   
  }
  else if (get("modal-config").style.display === "block")
  {     // End configuration mode.
    hide("modal-config");
  }
}

function startUp()
{
  get("btnSentOK").onclick = function()
  {
    history.back();
  };
  get("btnNotSent").onclick = function()
  {
    history.back();
  };
  get("stop").disabled = true;
  get("eval").onclick = function ()
  {
    dowork(2);
  };
  get("factor").onclick = function ()
  {
    dowork(0);
  };
  get("steps").onclick = function ()
  {
    dowork(4);
  };
  get("stop").onclick = function ()
  {
    endWorker();
    enableButtons(false);
    get("result").innerHTML = get("stopped").innerHTML;
  };
  get("helpbtn").onclick = function ()
  {
    show("help");
    hide("result");
  };
  get("poly").oninput = function ()
  {
    let input = get("poly");
    let loc = input.selectionStart;
    if (input.value.substring(loc-1, loc) === ".")
    {
      input.value = input.value.replace(".", "x^");
      setTimeout(function()
      {    // Workaround for Firefox on Android. Delete extra space.
        input.value = input.value.replace("x ^", "x^");
        input.selectionStart = loc + 2;
        input.selectionEnd = loc + 2;
      }, 30);   
    }
  };
  get("clrinput").onclick = function()
  {
    get("poly").value = "";
    get("poly").focus();
  };
  getConfig();
  get("formlink").onclick = clickFormLink;
  get("formcancel").onclick = function ()
  {
    history.back();
  };
  get("config").onclick = function()
  {
    verboseValue = config.charAt(1);
    prettyValue = config.charAt(2);
    CunninghamValue = config.charAt(3);
    get("digits").value = digits;
    get("hex").checked = (config.charAt(4) === "1");
    get("sep").selectedIndex = +config.charAt(6);
    history.pushState({id: 5}, "", location.href);
    show("modal-config");
  };
  get("close-config").onclick = function()
  {
    history.back();   // Close configuration mode.
  };
  get("cancel-config").onclick = function()
  {
    history.back();   // Close configuration mode.
  };
  get("save-config").onclick = function()
  {
    saveConfig();
    history.back();   // Close configuration mode.
  };
  get("comments").oninput = function(_event)
  {
    get("formsend").disabled = (get("comments").value === "");
  };
  get("formsend").onclick = formSend;

  let fromEcm = window.sessionStorage.getItem("F");
  let polyTextArea = get("poly");
  if (fromEcm != null)
  {    // Polynomial to factor coming from integer factorization calculator.
    window.sessionStorage.removeItem("F");
    polyTextArea.value = fromEcm;
    dowork(0);    // Factor polynomial.
  }
  fromEcm = window.sessionStorage.getItem("E");
  if (fromEcm != null)
  {    // Polynomial to factor coming from integer factorization calculator.
    window.sessionStorage.removeItem("E");
    polyTextArea.value = fromEcm;
    dowork(2);    // Evaluate polynomial.
  }
  let search = window.location.search;
  if (search.startsWith("?q="))
  {    // Process query string converting Tex to ASCII math.
    search = decodeURIComponent(search.substring(3));
    let fracNesting = new Array(300);
    let outBuffer = "";
    let nestingIndex = 0;
    let queryLength = search.length;
    let index = 0;
    while (index < queryLength)
    {
      let character = search.substring(index, index+1);
      if (character === "{")
      {        // Open paren in Tex.
        outBuffer += "(";
        nestingIndex++;
        index++;
      }
      else if (character === "}")
      {        // Close paren in Tex.
        outBuffer += ")";
        nestingIndex--;
        if (fracNesting[+nestingIndex] != null)
        {      // End of numerator. Insert slash.
          outBuffer += "/";
          fracNesting[+nestingIndex] = null;
        }
        index++;
      }
      else if (search.substring(index, index+5) === "\\frac")
      {        // Start of fraction. Indicate nesting index.
        fracNesting[+nestingIndex] = 1;
        index += 5;
      }
      else
      {        // Other character. Copy it as is.
        outBuffer += character;
        index++;
      }
    }
    polyTextArea.value = outBuffer;
    dowork(0);    // Factor polynomial.
  }
  registerServiceWorker();
}
if (getCalculatorCode("polfactW0000.wasm", workerParam))
{
  window.addEventListener("load", startUp);
  window.addEventListener("popstate", popstate);
  window["fromWorker"] = fromWorker;
}


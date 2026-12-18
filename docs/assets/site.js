/* moonopt site runtime: edition settings (theme, time zone, language), reading guard, small page helpers. */
(function () {
  "use strict";

  var doc = document.documentElement;
  var STORE = {
    theme: "moonopt-edition-theme",
    tz: "moonopt-edition-tz",
    lang: "moonopt-edition-lang"
  };
  var media = window.matchMedia ? window.matchMedia("(prefers-color-scheme: dark)") : null;
  var timer = null;

  function storeGet(key) {
    try { return sessionStorage.getItem(key); } catch (e) { return null; }
  }
  function storeSet(key, val) {
    try {
      if (val === null) sessionStorage.removeItem(key);
      else sessionStorage.setItem(key, val);
    } catch (e) {}
  }

  function validZone(zone) {
    if (!zone) return false;
    try {
      new Intl.DateTimeFormat("en-US", { timeZone: zone }).format(new Date());
      return true;
    } catch (e) {
      return false;
    }
  }

  function browserZone() {
    try { return Intl.DateTimeFormat().resolvedOptions().timeZone || "UTC"; }
    catch (e) { return "UTC"; }
  }

  function hourIn(zone) {
    try {
      var parts = new Intl.DateTimeFormat("en-US", {
        timeZone: zone, hour: "2-digit", hourCycle: "h23"
      }).formatToParts(new Date());
      for (var i = 0; i < parts.length; i++) {
        if (parts[i].type === "hour") return parseInt(parts[i].value, 10) % 24;
      }
    } catch (e) {}
    return new Date().getHours();
  }

  /* ---------- theme ---------- */
  function currentThemeMode() {
    var m = storeGet(STORE.theme);
    return (m === "light" || m === "dark" || m === "scheduled") ? m : "system";
  }

  function currentZone() {
    var z = storeGet(STORE.tz);
    return validZone(z) ? z : browserZone();
  }

  function resolveTheme(mode, zone) {
    if (mode === "light" || mode === "dark") return mode;
    if (mode === "scheduled") {
      var h = hourIn(zone);
      return (h >= 7 && h < 19) ? "light" : "dark";
    }
    return media && media.matches ? "dark" : "light";
  }

  var lastResolved = null;
  function applyTheme() {
    var mode = currentThemeMode();
    var zone = currentZone();
    var resolved = resolveTheme(mode, zone);
    doc.dataset.theme = resolved;
    doc.dataset.themeMode = mode;
    doc.style.colorScheme = resolved;
    if (resolved !== lastResolved) {
      lastResolved = resolved;
      try {
        window.dispatchEvent(new CustomEvent("moonopt:theme", { detail: { theme: resolved, mode: mode } }));
      } catch (e) {}
    }
    syncThemeUI(mode, zone);
  }

  function syncThemeUI(mode, zone) {
    document.querySelectorAll("input[data-theme-option]").forEach(function (el) {
      el.checked = el.value === mode;
    });
    document.querySelectorAll("[data-zone-input]").forEach(function (el) {
      if (document.activeElement !== el) el.value = zone;
    });
    var badge = document.querySelector("[data-edition-state]");
    if (badge) badge.textContent = mode === "scheduled" ? "07–19" : mode;
  }

  /* ---------- language ---------- */
  function detectLang() {
    var stored = storeGet(STORE.lang);
    if (stored === "en" || stored === "zh") return stored;
    var list = (navigator.languages && navigator.languages.length) ? navigator.languages : [navigator.language || "en"];
    var first = String(list[0] || "en").toLowerCase();
    return first.indexOf("zh") === 0 ? "zh" : "en";
  }

  function applyLang(lang) {
    document.querySelectorAll("[data-zh]").forEach(function (el) {
      if (!el.hasAttribute("data-en")) el.setAttribute("data-en", el.textContent);
      el.textContent = lang === "zh" ? el.getAttribute("data-zh") : el.getAttribute("data-en");
    });
    document.querySelectorAll("[data-zh-aria]").forEach(function (el) {
      if (!el.hasAttribute("data-en-aria")) el.setAttribute("data-en-aria", el.getAttribute("aria-label") || "");
      el.setAttribute("aria-label", lang === "zh" ? el.getAttribute("data-zh-aria") : el.getAttribute("data-en-aria"));
    });
    document.querySelectorAll("input[data-lang-option]").forEach(function (el) {
      el.checked = el.value === lang;
    });
    doc.lang = lang === "zh" ? "zh-CN" : "en";
    doc.dataset.lang = lang;
    try {
      window.dispatchEvent(new CustomEvent("moonopt:lang", { detail: { lang: lang } }));
    } catch (e) {}
  }

  /* ---------- wire controls ---------- */
  function init() {
    applyTheme();
    applyLang(detectLang());
    syncThemeUI(currentThemeMode(), currentZone());

    document.querySelectorAll("input[data-theme-option]").forEach(function (el) {
      el.addEventListener("change", function () {
        if (!el.checked) return;
        storeSet(STORE.theme, el.value === "system" ? null : el.value);
        applyTheme();
      });
    });

    document.querySelectorAll("[data-zone-input]").forEach(function (el) {
      function commit() {
        var v = el.value.trim();
        if (!v) {
          storeSet(STORE.tz, null);
          applyTheme();
          return;
        }
        if (validZone(v)) {
          storeSet(STORE.tz, v);
          el.removeAttribute("aria-invalid");
          applyTheme();
        } else {
          el.setAttribute("aria-invalid", "true");
        }
      }
      el.addEventListener("change", commit);
      el.addEventListener("blur", commit);
      el.addEventListener("keydown", function (e) {
        if (e.key === "Enter") { e.preventDefault(); commit(); el.blur(); }
      });
    });

    document.querySelectorAll("input[data-lang-option]").forEach(function (el) {
      el.addEventListener("change", function () {
        if (!el.checked) return;
        storeSet(STORE.lang, el.value);
        applyLang(el.value);
      });
    });

    if (media) {
      var onMedia = function () { if (currentThemeMode() === "system") applyTheme(); };
      if (media.addEventListener) media.addEventListener("change", onMedia);
      else if (media.addListener) media.addListener(onMedia);
    }

    if (timer) clearInterval(timer);
    timer = setInterval(function () {
      if (currentThemeMode() === "scheduled") applyTheme();
    }, 30000);

    /* close edition popover on outside click / Escape */
    document.addEventListener("click", function (e) {
      document.querySelectorAll("details.edition[open]").forEach(function (d) {
        if (!d.contains(e.target)) d.removeAttribute("open");
      });
    });
    document.addEventListener("keydown", function (e) {
      if (e.key === "Escape") {
        document.querySelectorAll("details.edition[open]").forEach(function (d) { d.removeAttribute("open"); });
      }
    });

    /* reading guard */
    document.addEventListener("dragstart", function (e) {
      var t = e.target;
      if (t && t.closest && t.closest("img, svg, canvas, a")) e.preventDefault();
    });

    document.addEventListener("keydown", function (e) {
      if ((e.ctrlKey || e.metaKey) && String(e.key).toLowerCase() === "a") {
        var a = document.activeElement;
        var tag = a && a.tagName;
        if (!(tag === "PRE" || tag === "CODE" || tag === "INPUT" || tag === "TEXTAREA")) {
          e.preventDefault();
        }
      }
    });

    /* guide / api table of contents highlight */
    var tocLinks = Array.prototype.slice.call(document.querySelectorAll(".toc a[href^='#'], .api-toc a[href^='#']"));
    if (tocLinks.length) {
      var markToc = function () {
        var y = window.scrollY + 120;
        var active = null;
        tocLinks.forEach(function (a) {
          var id = a.getAttribute("href").slice(1);
          var el = document.getElementById(id);
          if (el && el.offsetTop <= y) active = a;
        });
        tocLinks.forEach(function (a) { a.classList.toggle("on", a === active); });
      };
      window.addEventListener("scroll", markToc, { passive: true });
      markToc();
    }

    /* API reference filter */
    var filter = document.getElementById("api-filter");
    if (filter) {
      var count = document.getElementById("api-count");
      var entries = Array.prototype.slice.call(document.querySelectorAll(".api-entry"));
      var pkgs = Array.prototype.slice.call(document.querySelectorAll(".api-pkg"));
      var empty = document.querySelector(".api-empty");
      var applyFilter = function () {
        var q = filter.value.trim().toLowerCase();
        var shown = 0;
        pkgs.forEach(function (pkg) {
          var visibleInPkg = 0;
          pkg.querySelectorAll(".api-entry").forEach(function (entry) {
            var hay = (entry.getAttribute("data-name") + " " + entry.textContent).toLowerCase();
            var ok = !q || hay.indexOf(q) !== -1;
            entry.style.display = ok ? "" : "none";
            if (ok) { visibleInPkg++; shown++; }
          });
          pkg.style.display = visibleInPkg ? "" : "none";
        });
        if (count) count.textContent = shown + " / " + entries.length + " entries";
        if (empty) empty.style.display = shown ? "none" : "block";
      };
      filter.addEventListener("input", applyFilter);
      applyFilter();
    }
  }

  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();

  window.MoonoptEdition = {
    getLang: detectLang,
    getTheme: currentThemeMode,
    getZone: currentZone,
    setLang: function (lang) { storeSet(STORE.lang, lang); applyLang(lang); }
  };
})();

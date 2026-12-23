(function(){
  "use strict";
  function applyLang(lang){
    if (lang !== "zh" && lang !== "en") { return; }
    document.documentElement.lang = lang;
    document.querySelectorAll("[data-i18n]").forEach(function(el){
      var v = el.getAttribute("data-" + lang);
      if (v !== null) { el.textContent = v; }
    });
    document.querySelectorAll("[data-lang-btn]").forEach(function(b){
      b.disabled = (b.getAttribute("data-lang-btn") === lang);
    });
    // the pager's "page 2 of 7" line is built at runtime, so it has to be
    // rebuilt when the language changes
    pagers.forEach(function(refresh){ refresh(); });
    document.querySelectorAll("[data-print]").forEach(function(b){
      b.setAttribute("aria-label", b.textContent.trim());
    });
    filters.forEach(function(refresh){ refresh(); });
    try { localStorage.setItem("pgqc.lang", lang); } catch (e) {}
  }
  var pagers = [], filters = [];
  function initFilters(){
    document.querySelectorAll("[data-issue-box]").forEach(function(box){
      var issues = Array.from(box.querySelectorAll("[data-issue]"));
      var buttons = box.querySelectorAll("[data-severity]");
      var input = box.querySelector("[data-issue-search]");
      var empty = box.querySelector(".filter-empty");
      var count = box.querySelector(".count");
      if (!issues.length) return;
      var severity = "all";
      function refresh(){
        var query = input ? input.value.toLowerCase().trim() : "";
        var n = 0;
        issues.forEach(function(issue){
          var matches = severity === "all" || issue.dataset.issue === severity;
          issue.hidden = !matches || (query !== "" && !issue.textContent.toLowerCase().includes(query));
          if (!issue.hidden) n++;
        });
        count.textContent = n;
        empty.hidden = n > 0;
      }
      buttons.forEach(function(button){
        button.addEventListener("click", function(){
          severity = button.dataset.severity;
          buttons.forEach(function(b){ b.setAttribute("aria-pressed", b === button ? "true" : "false"); });
          refresh();
        });
      });
      if (input) input.addEventListener("input", refresh);
      filters.push(refresh);
    });
  }
  function initPagers(){
    document.querySelectorAll("[data-paged]").forEach(function(box){
      var size = parseInt(box.getAttribute("data-page-size"), 10) || 50;
      var rows = Array.prototype.slice.call(
        box.querySelectorAll("tbody tr"));
      var info = box.querySelector("[data-pager-info]");
      var prev = box.querySelector("[data-pager-prev]");
      var next = box.querySelector("[data-pager-next]");
      if (rows.length <= size) {
        // one page: a pager with nothing to page is noise
        var bar = box.querySelector(".pager");
        if (bar) { bar.style.display = "none"; }
        return;
      }
      var page = 0, pages = Math.ceil(rows.length / size);
      function label(el, kind){
        var lang = document.documentElement.lang || "en";
        return el.getAttribute("data-" + kind + "-" + lang) ||
               el.getAttribute("data-" + kind + "-en");
      }
      function show(){
        rows.forEach(function(r, i){
          r.style.display = (i >= page*size && i < (page+1)*size) ? "" : "none";
        });
        if (info) {
          // each language carries its own page phrase: word order differs
          // (en "Page 2 of 7", zh "第 2 页 / 共 7 页"), so the pieces are not
          // concatenated in a fixed order
          info.textContent = label(info, "page").replace("{p}", page+1)
            .replace("{n}", pages) + " (" + rows.length + " " +
            label(info, "rows") + ")";
        }
        if (prev) { prev.disabled = (page === 0); }
        if (next) { next.disabled = (page >= pages - 1); }
      }
      if (prev) { prev.addEventListener("click", function(){
        if (page > 0) { page -= 1; show(); } }); }
      if (next) { next.addEventListener("click", function(){
        if (page < pages - 1) { page += 1; show(); } }); }
      pagers.push(show);
      show();
    });
  }
  function initTabs(){
    var root = document.documentElement;
    var buttons = Array.prototype.slice.call(document.querySelectorAll("[data-panel-target]"));
    var panels = Array.prototype.slice.call(document.querySelectorAll(".panel"));
    if (!buttons.length || !panels.length) { return; }
    root.classList.add("js-tabs");
    function activate(target, updateHash){
      if (!panels.some(function(p){ return p.id === target; })) { target = "overview"; }
      buttons.forEach(function(btn){
        var on = btn.getAttribute("data-panel-target") === target;
        btn.setAttribute("aria-selected", on ? "true" : "false");
        btn.setAttribute("tabindex", on ? "0" : "-1");
        btn.classList.toggle("active", on);
      });
      panels.forEach(function(panel){ panel.hidden = panel.id !== target; });
      var active = document.querySelector(".tab-btn.active");
      if (active) {
        var parent = active.parentElement;
        var rect = active.getBoundingClientRect(), area = parent.getBoundingClientRect();
        if (rect.left < area.left || rect.right > area.right) {
          parent.scrollLeft += rect.left - area.left - (parent.clientWidth - rect.width)/2;
        }
      }
      if (updateHash) {
        window.scrollTo(0, 0);
        try { history.replaceState(null, "", "#" + target); } catch (e) {}
      }
    }
    buttons.forEach(function(btn, index){
      btn.addEventListener("click", function(event){
        event.preventDefault();
        activate(btn.getAttribute("data-panel-target"), true);
      });
      btn.addEventListener("keydown", function(event){
        if (!["ArrowRight","ArrowLeft","Home","End"].includes(event.key)) { return; }
        event.preventDefault();
        var step = event.key === "ArrowRight" ? 1 : -1;
        var next = buttons[(index + step + buttons.length) % buttons.length];
        if (event.key === "Home") next = buttons[0];
        if (event.key === "End") next = buttons[buttons.length-1];
        next.focus({preventScroll:true});
        activate(next.getAttribute("data-panel-target"), true);
      });
    });
    Array.prototype.forEach.call(document.querySelectorAll("[data-panel-link]"), function(link){
      link.addEventListener("click", function(event){
        event.preventDefault();
        var target = link.getAttribute("data-panel-link");
        activate(target, true);
        document.querySelector(".tab-btn.active").focus({preventScroll:true});
      });
    });
    window.addEventListener("hashchange", function(){ activate(location.hash.slice(1), false); });
    var initial = (location.hash || "").replace(/^#/, "");
    if (initial === "overview" || document.getElementById(initial)) {
      activate(initial, false);
    } else { activate("overview", false); }
  }
  document.addEventListener("DOMContentLoaded", function(){
    document.documentElement.classList.add("js-ready");
    initFilters();
    document.querySelector("[data-print]").addEventListener("click", function(){ window.print(); });
    var closed = [];
    window.addEventListener("beforeprint", function(){
      closed = Array.from(document.querySelectorAll("details:not([open])"));
      closed.forEach(function(el){ el.open = true; });
      document.querySelectorAll("[data-issue-box]").forEach(function(box){
        box.querySelector(".count").textContent = box.querySelectorAll("[data-issue]").length;
      });
    });
    window.addEventListener("afterprint", function(){
      closed.forEach(function(el){ el.open = false; });
      closed = [];
      filters.forEach(function(refresh){ refresh(); });
    });
    initPagers();
    initTabs();
    var lang = document.body.getAttribute("data-default-lang") || "en";
    try { var s = localStorage.getItem("pgqc.lang"); if (s) { lang = s; } }
    catch (e) {}
    applyLang(lang);
    document.querySelectorAll("[data-lang-btn]").forEach(function(b){
      b.addEventListener("click", function(){
        applyLang(b.getAttribute("data-lang-btn"));
      });
    });
  });
})();

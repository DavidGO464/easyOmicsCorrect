// Native options and file placeholders have no child markup for bilingual labels.
(function () {
  function applyLanguage() {
    const selector = document.getElementById("language");
    const lang = selector && selector.value === "es" ? "es" : "en";
    document.documentElement.lang = lang;
    document.querySelectorAll("option[data-en]").forEach(function (option) {
      const label = option.dataset[lang];
      if (option.textContent !== label) option.textContent = label;
    });
    const shell = document.getElementById("locale-settings");
    if (shell) document.querySelectorAll(".shiny-input-container .input-group input[readonly]").forEach(function (field) {
      field.placeholder = shell.dataset[lang];
    });
  }
  function translateUpload() {
    const shell = document.getElementById("locale-settings");
    if (!shell) return;
    const labels = [shell.dataset.uploadEn, shell.dataset.uploadEs];
    const translated = labels[document.documentElement.lang === "es" ? 1 : 0];
    document.querySelectorAll(".shiny-file-input-progress .progress-bar").forEach(function (bar) {
      if (labels.includes(bar.textContent) && bar.textContent !== translated) bar.textContent = translated;
    });
  }
  document.addEventListener("DOMContentLoaded", function () {
    applyLanguage();
    const observer = new MutationObserver(translateUpload);
    document.querySelectorAll(".shiny-file-input-progress").forEach(function (bar) {
      observer.observe(bar, {childList: true, subtree: true, characterData: true});
    });
  });
  document.addEventListener("change", function (event) {
    if (event.target.id === "language") { applyLanguage(); translateUpload(); }
  });
  $(document).on("shiny:bound", function (event) {
    if (event.target.tagName === "SELECT") applyLanguage();
  });
}());

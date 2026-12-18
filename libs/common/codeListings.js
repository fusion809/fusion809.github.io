/* Interactive toggle and numbering fallback for \codelisting{label}{caption}. */
(function () {
  function enhance() {
    var listings = Array.prototype.slice.call(document.querySelectorAll(".code-listing"));
    listings.forEach(function (listingElement) {
      var label = listingElement.id || "";

      var button = listingElement.querySelector(".code-listing-toggle");
      var pre = listingElement.querySelector("pre");
      if (button && pre) {
        if (!pre.hidden) pre.hidden = true;
        button.addEventListener("click", function () {
          pre.hidden = !pre.hidden;
          button.textContent = pre.hidden ? "Show code" : "Hide code";
          button.setAttribute("aria-expanded", String(!pre.hidden));
        });
        listingElement.addEventListener("code-listing:reveal", function () {
          if (pre.hidden) button.click();
        });
      }

      if (label) {
        document.querySelectorAll(".code-listing-ref[data-label='" + label + "'] .code-listing-number").forEach(function (numberLink) {
          numberLink.addEventListener("click", function () {
            listingElement.dispatchEvent(new Event("code-listing:reveal"));
          });
        });
      }
    });
  }

  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", enhance);
  else enhance();
})();

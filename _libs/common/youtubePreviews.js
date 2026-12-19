(function () {
  "use strict";

  var youtubeApiPromise;

  function loadYouTubeAPI() {
    if (window.YT && window.YT.Player) return Promise.resolve(window.YT);
    if (youtubeApiPromise) return youtubeApiPromise;

    youtubeApiPromise = new Promise(function (resolve) {
      var previousCallback = window.onYouTubeIframeAPIReady;
      window.onYouTubeIframeAPIReady = function () {
        if (typeof previousCallback === "function") previousCallback();
        resolve(window.YT);
      };
      var script = document.createElement("script");
      script.src = "https://www.youtube.com/iframe_api";
      document.head.appendChild(script);
    });
    return youtubeApiPromise;
  }

  function youtubeId(url) {
    var host = url.hostname.toLowerCase().replace(/^www\./, "");
    var parts = url.pathname.split("/").filter(Boolean);
    var id = "";

    if (host === "youtu.be") {
      id = parts[0] || "";
    } else if (host === "youtube.com" || host === "m.youtube.com" || host === "youtube-nocookie.com") {
      if (url.pathname === "/watch") id = url.searchParams.get("v") || "";
      else if (["embed", "shorts", "live", "v"].includes(parts[0])) id = parts[1] || "";
    }

    return /^[\w-]{11}$/.test(id) ? id : "";
  }

  function addPreviews() {
    document.querySelectorAll("a[href]").forEach(function (link) {
      if (link.closest(".youtube-video-preview")) return;

      var videoId;
      try {
        videoId = youtubeId(new URL(link.href, document.baseURI));
      } catch (_) {
        return;
      }
      if (!videoId) return;

      var preview = document.createElement("span");
      preview.className = "youtube-video-preview";
      preview.setAttribute("aria-hidden", "true");
      var image = document.createElement("img");
      image.src = "https://i.ytimg.com/vi/" + videoId + "/hqdefault.jpg";
      image.alt = "";
      image.loading = "lazy";
      preview.appendChild(image);
      var player = null;

      link.classList.add("youtube-video-link");
      link.insertAdjacentElement("afterend", preview);
      link.addEventListener("mouseenter", function () {
        if (!preview.classList.contains("is-open")) preview.classList.add("is-visible");
      });
      link.addEventListener("mouseleave", function () {
        if (!preview.classList.contains("is-open")) preview.classList.remove("is-visible");
      });
      link.addEventListener("click", function (event) {
        event.preventDefault();
        if (preview.classList.contains("is-open")) {
          if (player) player.destroy();
          player = null;
          preview.classList.remove("is-open", "is-visible");
          preview.replaceChildren(image);
          return;
        }

        var frame = document.createElement("iframe");
        frame.src = "https://www.youtube-nocookie.com/embed/" + videoId + "?autoplay=1&enablejsapi=1&origin=" + encodeURIComponent(window.location.origin);
        frame.title = "YouTube video player";
        frame.allow = "accelerometer; autoplay; clipboard-write; encrypted-media; gyroscope; picture-in-picture; web-share";
        frame.referrerPolicy = "strict-origin-when-cross-origin";
        frame.allowFullscreen = true;
        preview.replaceChildren(frame);
        preview.classList.add("is-visible", "is-open");

        loadYouTubeAPI().then(function (YT) {
          if (!preview.classList.contains("is-open") || !frame.isConnected) return;
          player = new YT.Player(frame, {
            events: {
              onError: function (event) {
                if ([101, 150].includes(event.data)) window.location.assign(link.href);
              }
            }
          });
        });
      });
    });
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", addPreviews, { once: true });
  } else {
    addPreviews();
  }
})();

/* ==========================================================================
 * assets/report.js — Self-contained enhancements for the Myelometry HTML report
 * Features:
 *   1. Top reading progress hairline
 *   2. System-aware Light lab / TEM Darkroom toggle (color-scheme synced)
 *   3. Protocol specification header + "[!] Do not" row inside .box callouts
 *   4. Semantic QC/check table badges, row highlighting, and scroll regions
 *   5. Architectural rail TOC over #TOC.tocify (indices, bracketed QC
 *      flags, instant filter (/), scrollspy accordion, collapsible 48 px
 *      indexed mini-rail)
 *   6. Microscopy plate framing + native <dialog> lightbox with Prev/Next
 * Zero external network requests.
 * ========================================================================== */
(function () {
    "use strict";

    var THEME_KEY = "tem-report-theme";
    var themeButtons = [];
    var themeIconButtons = [];
    var tableScrollSync = null;
    var darkMediaQuery = window.matchMedia ? window.matchMedia("(prefers-color-scheme: dark)") : null;

    function createSvgEl(tag, attrs) {
        var el = document.createElementNS("http://www.w3.org/2000/svg", tag);
        if (attrs) {
            Object.keys(attrs).forEach(function (key) {
                el.setAttribute(key, attrs[key]);
            });
        }
        return el;
    }

    function createRailSvg(kind) {
        var size = (kind === "moon" || kind === "sun") ? "13" : "14";
        var svg = createSvgEl("svg", {
            width: size,
            height: size,
            viewBox: "0 0 16 16",
            fill: "none",
            stroke: "currentColor",
            "stroke-width": "1.5",
            "stroke-linecap": "square",
            "stroke-linejoin": "miter",
            "aria-hidden": "true"
        });

        if (kind === "collapse") {
            svg.appendChild(createSvgEl("rect", { x: "1.5", y: "2.5", width: "13", height: "11" }));
            svg.appendChild(createSvgEl("line", { x1: "6", y1: "2.5", x2: "6", y2: "13.5" }));
            svg.appendChild(createSvgEl("polyline", { points: "11.5,6 9,8 11.5,10" }));
        } else if (kind === "expand") {
            svg.appendChild(createSvgEl("rect", { x: "1.5", y: "2.5", width: "13", height: "11" }));
            svg.appendChild(createSvgEl("line", { x1: "5.5", y1: "2.5", x2: "5.5", y2: "13.5" }));
            svg.appendChild(createSvgEl("polyline", { points: "8.5,6 11,8 8.5,10" }));
        } else if (kind === "moon") {
            svg.appendChild(createSvgEl("path", { d: "M12.5 10.2A5.2 5.2 0 0 1 5.8 3.5a5.2 5.2 0 1 0 6.7 6.7Z" }));
        } else if (kind === "sun") {
            svg.appendChild(createSvgEl("circle", { cx: "8", cy: "8", r: "2.8" }));
            svg.appendChild(createSvgEl("line", { x1: "8", y1: "1.5", x2: "8", y2: "3.3" }));
            svg.appendChild(createSvgEl("line", { x1: "8", y1: "12.7", x2: "8", y2: "14.5" }));
            svg.appendChild(createSvgEl("line", { x1: "1.5", y1: "8", x2: "3.3", y2: "8" }));
            svg.appendChild(createSvgEl("line", { x1: "12.7", y1: "8", x2: "14.5", y2: "8" }));
            svg.appendChild(createSvgEl("line", { x1: "3.4", y1: "3.4", x2: "4.7", y2: "4.7" }));
            svg.appendChild(createSvgEl("line", { x1: "11.3", y1: "11.3", x2: "12.6", y2: "12.6" }));
            svg.appendChild(createSvgEl("line", { x1: "12.6", y1: "3.4", x2: "11.3", y2: "4.7" }));
            svg.appendChild(createSvgEl("line", { x1: "4.7", y1: "11.3", x2: "3.4", y2: "12.6" }));
        }
        return svg;
    }

    function ensureColorSchemeMeta() {
        var meta = document.querySelector('meta[name="color-scheme"]');
        if (!meta && document.head) {
            meta = document.createElement("meta");
            meta.setAttribute("name", "color-scheme");
            meta.setAttribute("content", "light dark");
            document.head.appendChild(meta);
        }
        return meta;
    }

    function getOsTheme() {
        return darkMediaQuery && darkMediaQuery.matches ? "dark" : "light";
    }

    function readStoredTheme() {
        try {
            var saved = window.localStorage.getItem(THEME_KEY);
            if (saved === "light" || saved === "dark") {
                return saved;
            }
        } catch (err) {
            /* ignore storage restrictions on file:// */
        }
        return null;
    }

    function storeTheme(theme) {
        try {
            window.localStorage.setItem(THEME_KEY, theme);
        } catch (err) {
            /* ignore storage restrictions */
        }
    }

    function removeStoredTheme() {
        try {
            window.localStorage.removeItem(THEME_KEY);
        } catch (err) {
            /* ignore storage restrictions */
        }
    }

    function getRenderedTheme() {
        return readStoredTheme() || getOsTheme();
    }

    function syncThemeButtons(renderedTheme) {
        var isDark = renderedTheme === "dark";
        var label = isDark ? "Switch to Light lab mode" : "Switch to TEM Darkroom mode";
        themeButtons.forEach(function (btn) {
            btn.setAttribute("aria-pressed", isDark ? "true" : "false");
            btn.textContent = isDark ? "Light lab" : "Darkroom";
            btn.setAttribute("title", label);
        });
        themeIconButtons.forEach(function (btn) {
            btn.setAttribute("aria-pressed", isDark ? "true" : "false");
            btn.setAttribute("aria-label", label);
            btn.setAttribute("title", label);
            btn.textContent = "";
            btn.appendChild(createRailSvg(isDark ? "sun" : "moon"));
        });
    }

    function applyTheme(overrideTheme) {
        var meta = ensureColorSchemeMeta();
        if (overrideTheme === "light" || overrideTheme === "dark") {
            document.documentElement.setAttribute("data-theme", overrideTheme);
            if (meta) {
                meta.setAttribute("content", overrideTheme);
            }
            syncThemeButtons(overrideTheme);
        } else {
            document.documentElement.removeAttribute("data-theme");
            if (meta) {
                meta.setAttribute("content", "light dark");
            }
            syncThemeButtons(getOsTheme());
        }
    }

    function toggleTheme() {
        var rendered = getRenderedTheme();
        var target = rendered === "dark" ? "light" : "dark";
        var osTheme = getOsTheme();
        if (target === osTheme) {
            removeStoredTheme();
            applyTheme(null);
        } else {
            storeTheme(target);
            applyTheme(target);
        }
    }

    function registerThemeButton(btn) {
        themeButtons.push(btn);
        btn.addEventListener("click", toggleTheme);
        syncThemeButtons(getRenderedTheme());
    }

    function registerThemeIconButton(btn) {
        themeIconButtons.push(btn);
        btn.addEventListener("click", toggleTheme);
        syncThemeButtons(getRenderedTheme());
    }

    function initTheme() {
        applyTheme(readStoredTheme());
        if (darkMediaQuery) {
            var onSystemChange = function () {
                if (!readStoredTheme()) {
                    applyTheme(null);
                }
            };
            if (typeof darkMediaQuery.addEventListener === "function") {
                darkMediaQuery.addEventListener("change", onSystemChange);
            } else if (typeof darkMediaQuery.addListener === "function") {
                darkMediaQuery.addListener(onSystemChange);
            }
        }
        window.addEventListener("storage", function (ev) {
            if (ev && ev.key === THEME_KEY) {
                applyTheme(readStoredTheme());
            }
        });
    }

    function initProgressBar() {
        var barWrap = document.createElement("div");
        barWrap.className = "tem-progress";
        barWrap.setAttribute("aria-hidden", "true");

        var bar = document.createElement("div");
        bar.className = "tem-progress-bar";
        barWrap.appendChild(bar);
        document.body.appendChild(barWrap);

        var ticking = false;
        function update() {
            ticking = false;
            var doc = document.documentElement;
            var scrollTop = window.scrollY || doc.scrollTop || 0;
            var maxScroll = (doc.scrollHeight || 0) - window.innerHeight;
            var pct = maxScroll > 0 ? Math.min(100, Math.max(0, (scrollTop / maxScroll) * 100)) : 0;
            bar.style.width = pct.toFixed(1) + "%";
        }

        window.addEventListener("scroll", function () {
            if (!ticking) {
                ticking = true;
                window.requestAnimationFrame(update);
            }
        }, { passive: true });
        update();
    }

    function enhanceCallouts() {
        var boxes = document.querySelectorAll(".box");
        for (var i = 0; i < boxes.length; i++) {
            var box = boxes[i];
            if (!box.querySelector(".tem-spec-bar")) {
                var bar = document.createElement("div");
                bar.className = "tem-spec-bar";
                bar.setAttribute("aria-hidden", "true");
                bar.textContent = "Protocol specification";
                box.insertBefore(bar, box.firstChild);
            }
        }

        var paragraphs = document.querySelectorAll(".box p");
        for (var j = 0; j < paragraphs.length; j++) {
            var p = paragraphs[j];
            var txt = (p.textContent || "").trim();
            if (/^Do not\b/i.test(txt)) {
                p.classList.add("tem-box-donot");
            }
        }
    }

    function enhanceCheckTables() {
        var tables = document.querySelectorAll(".tem-table");
        for (var t = 0; t < tables.length; t++) {
            var table = tables[t];
            var statusCols = [];
            var headers = table.querySelectorAll("thead th");
            for (var h = 0; h < headers.length; h++) {
                var headTxt = (headers[h].textContent || "").trim().toLowerCase();
                if (headTxt === "result" || headTxt === "status") {
                    statusCols.push(h);
                }
            }

            var rows = table.querySelectorAll("tbody tr");
            for (var r = 0; r < rows.length; r++) {
                var row = rows[r];
                var allCells = row.querySelectorAll("td");
                if (allCells.length === 0) {
                    continue;
                }

                var targets = [];
                if (statusCols.length > 0) {
                    for (var s = 0; s < statusCols.length; s++) {
                        if (statusCols[s] < allCells.length) {
                            targets.push(allCells[statusCols[s]]);
                        }
                    }
                } else {
                    for (var c = 0; c < allCells.length; c++) {
                        targets.push(allCells[c]);
                    }
                }

                for (var i = 0; i < targets.length; i++) {
                    var cell = targets[i];
                    var val = (cell.textContent || "").trim().toUpperCase();
                    if (val !== "PASS" && val !== "WARN" && val !== "FAIL") {
                        continue;
                    }
                    var statusCls = "tem-badge-" + val.toLowerCase();
                    var existingBadge = cell.querySelector(".tem-badge");
                    var alreadyBadged = existingBadge &&
                        existingBadge.classList.contains(statusCls) &&
                        (existingBadge.textContent || "").trim().toUpperCase() === val &&
                        cell.childElementCount === 1 &&
                        cell.firstElementChild === existingBadge;

                    if (!alreadyBadged) {
                        var span = document.createElement("span");
                        span.className = "tem-badge " + statusCls;
                        span.textContent = val;
                        cell.textContent = "";
                        cell.appendChild(span);
                    }

                    if (val === "FAIL") {
                        row.classList.add("tem-row-fail");
                    } else if (val === "WARN") {
                        row.classList.add("tem-row-warn");
                    }
                }

                var rowStyle = row.getAttribute("style") || "";
                if (/8b0000|139,\s*0,\s*0/i.test(rowStyle)) {
                    row.classList.add("tem-row-fail");
                } else if (/9a6700|154,\s*103,\s*0/i.test(rowStyle)) {
                    row.classList.add("tem-row-warn");
                }
                for (var j = 0; j < allCells.length; j++) {
                    var cellStyle = allCells[j].getAttribute("style") || "";
                    if (/8b0000|139,\s*0,\s*0/i.test(cellStyle)) {
                        row.classList.add("tem-row-fail");
                    } else if (/9a6700|154,\s*103,\s*0/i.test(cellStyle)) {
                        row.classList.add("tem-row-warn");
                    }
                }

                if (row.classList.contains("tem-row-fail") || row.classList.contains("tem-row-warn")) {
                    row.style.removeProperty("color");
                    for (var k = 0; k < allCells.length; k++) {
                        allCells[k].style.removeProperty("color");
                    }
                }
            }
        }
    }

    function enhanceTableScroll() {
        var tables = Array.prototype.slice.call(document.querySelectorAll(".tem-table"));
        if (tables.length === 0) {
            return;
        }
        var entries = [];
        var capCounter = 0;
        var listenedDetails = [];

        tables.forEach(function (table) {
            if (!table.parentNode) {
                return;
            }
            var wrap = table.parentElement;
            if (!wrap || !wrap.classList.contains("tem-table-scroll")) {
                wrap = document.createElement("div");
                wrap.className = "tem-table-scroll";
                table.parentNode.insertBefore(wrap, table);
                wrap.appendChild(table);
            }

            var cap = table.querySelector("caption");
            var labelId = "";
            var fallbackLabel = "";
            if (cap && cap.textContent && cap.textContent.trim()) {
                if (!cap.id) {
                    capCounter += 1;
                    cap.id = "tem-table-caption-" + String(capCounter);
                }
                labelId = cap.id;
            } else {
                fallbackLabel = findHeadingFor(table) + " table";
            }
            entries.push({
                wrap: wrap,
                table: table,
                labelId: labelId,
                fallbackLabel: fallbackLabel
            });

            var details = table.closest("details");
            while (details) {
                if (listenedDetails.indexOf(details) === -1) {
                    listenedDetails.push(details);
                }
                details = details.parentElement ? details.parentElement.closest("details") : null;
            }
        });

        function syncScrollRegions() {
            entries.forEach(function (entry) {
                var overflowing = entry.table.scrollWidth > entry.wrap.clientWidth + 1;
                entry.wrap.classList.toggle("is-scrollable", overflowing);
                if (overflowing) {
                    entry.wrap.setAttribute("tabindex", "0");
                    entry.wrap.setAttribute("role", "region");
                    if (entry.labelId) {
                        entry.wrap.setAttribute("aria-labelledby", entry.labelId);
                        entry.wrap.removeAttribute("aria-label");
                    } else {
                        entry.wrap.setAttribute("aria-label", entry.fallbackLabel);
                        entry.wrap.removeAttribute("aria-labelledby");
                    }
                } else {
                    entry.wrap.removeAttribute("tabindex");
                    entry.wrap.removeAttribute("role");
                    entry.wrap.removeAttribute("aria-labelledby");
                    entry.wrap.removeAttribute("aria-label");
                }
            });
        }

        tableScrollSync = syncScrollRegions;
        syncScrollRegions();

        listenedDetails.forEach(function (detailsEl) {
            detailsEl.addEventListener("toggle", function () {
                window.requestAnimationFrame(syncScrollRegions);
            });
        });

        var resizeTick = false;
        window.addEventListener("resize", function () {
            if (!resizeTick) {
                resizeTick = true;
                window.requestAnimationFrame(function () {
                    resizeTick = false;
                    syncScrollRegions();
                });
            }
        }, { passive: true });
    }

    function decorateSectionHeadings() {
        var headings = document.querySelectorAll(".toc-content .section.level1 > h1");
        for (var i = 0; i < headings.length; i++) {
            var h = headings[i];
            if (h.classList.contains("toc-ignore") || h.querySelector(".tem-h1-num")) {
                continue;
            }
            var raw = (h.textContent || "").trim();
            var match = /^(\d+)\.\s+(.+)$/.exec(raw);
            if (!match) {
                continue;
            }
            var num = parseInt(match[1], 10);
            var padded = num < 10 ? "0" + String(num) : String(num);
            var numSpan = document.createElement("span");
            numSpan.className = "tem-h1-num";
            numSpan.textContent = padded;

            var titleSpan = document.createElement("span");
            titleSpan.textContent = match[2];

            h.textContent = "";
            h.appendChild(numSpan);
            h.appendChild(document.createTextNode(" "));
            h.appendChild(titleSpan);
        }
    }

    function readReportMeta() {
        var el = document.getElementById("tem-report-meta");
        if (!el || !el.textContent) {
            return null;
        }
        try {
            return JSON.parse(el.textContent);
        } catch (err) {
            return null;
        }
    }

    function createPhaseHeading(label) {
        var div = document.createElement("div");
        div.className = "tem-toc-phase";
        div.textContent = label;
        return div;
    }

    function createBadge(text, cls, title) {
        var span = document.createElement("span");
        span.className = "tem-toc-badge " + cls;
        span.textContent = text;
        if (title) {
            span.setAttribute("title", title);
        }
        return span;
    }

    function qcBadgeClass(warnCount, failCount) {
        if (failCount > 0) {
            return "is-fail";
        }
        if (warnCount > 0) {
            return "is-warn";
        }
        return "is-pass";
    }

    function buildHeaderBadge(labelText, meta) {
        if (/^1\./.test(labelText) && meta && typeof meta.qc_input_total === "number" && meta.qc_input_total > 0) {
            return createBadge(
                "[" + String(meta.qc_input_pass) + "/" + String(meta.qc_input_total) + "]",
                qcBadgeClass(meta.qc_input_warn, meta.qc_input_fail),
                "Input contract checks (Section 1)"
            );
        }
        if (/^2\./.test(labelText) && meta) {
            if (typeof meta.qc_extra_total === "number" && meta.qc_extra_total > 0) {
                return createBadge(
                    "[" + String(meta.qc_extra_pass) + "/" + String(meta.qc_extra_total) + "]",
                    qcBadgeClass(meta.qc_extra_warn, meta.qc_extra_fail),
                    "Dataset-level consistency checks (Section 2.2)"
                );
            }
        }
        return null;
    }

    function deriveMiniCode(labelText) {
        var numMatch = /^(\d+)\.\s*(.+)$/.exec(labelText);
        if (numMatch) {
            var num = parseInt(numMatch[1], 10);
            return num < 10 ? "0" + String(num) : String(num);
        }
        if (/^Recovery\b/i.test(labelText)) {
            return "RT";
        }
        var words = labelText.replace(/[^A-Za-z0-9\s]+/g, " ").trim().split(/\s+/);
        if (words.length >= 2 && words[0] && words[1]) {
            return (words[0].charAt(0) + words[1].charAt(0)).toUpperCase();
        }
        if (words.length === 1 && words[0]) {
            return words[0].slice(0, 2).toUpperCase();
        }
        return "--";
    }

    function formatTocHeader(headerEl, labelText, meta) {
        var topItem = headerEl.querySelector(".tocify-item");
        if (!topItem) {
            return {
                topItem: null,
                code: deriveMiniCode(labelText),
                rawTitle: labelText,
                badgeText: "",
                badgeClass: ""
            };
        }

        var badge = buildHeaderBadge(labelText, meta);
        var badgeText = badge ? badge.textContent : "";
        var badgeClass = "";
        if (badge) {
            if (badge.classList.contains("is-fail")) {
                badgeClass = "is-fail";
            } else if (badge.classList.contains("is-warn")) {
                badgeClass = "is-warn";
            } else if (badge.classList.contains("is-pass")) {
                badgeClass = "is-pass";
            }
        }

        if (!topItem.querySelector(".tem-toc-label")) {
            var labelWrap = document.createElement("span");
            labelWrap.className = "tem-toc-label";

            var numMatch = /^(\d+)\.\s*(.+)$/.exec(labelText);
            if (numMatch) {
                var num = parseInt(numMatch[1], 10);
                var idxSpan = document.createElement("span");
                idxSpan.className = "tem-toc-idx";
                idxSpan.textContent = num < 10 ? "0" + String(num) : String(num);

                var textSpan = document.createElement("span");
                textSpan.className = "tem-toc-text";
                textSpan.textContent = numMatch[2];

                labelWrap.appendChild(idxSpan);
                labelWrap.appendChild(textSpan);
            } else {
                var plainSpan = document.createElement("span");
                plainSpan.className = "tem-toc-text";
                plainSpan.textContent = labelText;
                labelWrap.appendChild(plainSpan);
            }

            topItem.textContent = "";
            topItem.appendChild(labelWrap);
            if (badge) {
                topItem.appendChild(badge);
            }
        }

        return {
            topItem: topItem,
            code: deriveMiniCode(labelText),
            rawTitle: labelText,
            badgeText: badgeText,
            badgeClass: badgeClass
        };
    }

    function initHudSidebar() {
        var toc = document.getElementById("TOC");
        if (!toc) {
            decorateSectionHeadings();
            return;
        }

        function buildHud() {
            if (toc.getAttribute("data-tem-hud") === "1") {
                return true;
            }
            var headers = Array.prototype.slice.call(toc.querySelectorAll(".tocify-header"));
            if (headers.length === 0) {
                return false;
            }

            toc.setAttribute("data-tem-hud", "1");
            toc.setAttribute("role", "navigation");
            toc.setAttribute("aria-label", "Table of contents");
            toc.classList.add("tem-hud-ready");
            document.body.classList.add("tem-rail-ready");

            decorateSectionHeadings();
            var meta = readReportMeta();

            /* Expanded rail container */
            var fullRail = document.createElement("div");
            fullRail.className = "tem-rail-full";

            /* Top index header + collapse toggle + search + expand-all bar */
            var head = document.createElement("div");
            head.className = "tem-toc-head";

            var topRow = document.createElement("div");
            topRow.className = "tem-toc-top-row";

            var titleBar = document.createElement("div");
            titleBar.className = "tem-toc-title";
            titleBar.textContent = "Index // " + String(headers.length) + " sections";

            var headCollapseBtn = document.createElement("button");
            headCollapseBtn.type = "button";
            headCollapseBtn.className = "tem-rail-icon-btn tem-rail-collapse-btn";
            headCollapseBtn.setAttribute("aria-label", "Collapse sidebar");
            headCollapseBtn.setAttribute("aria-expanded", "true");
            headCollapseBtn.setAttribute("aria-controls", "TOC");
            headCollapseBtn.setAttribute("title", "Collapse sidebar");
            headCollapseBtn.appendChild(createRailSvg("collapse"));

            topRow.appendChild(titleBar);
            topRow.appendChild(headCollapseBtn);

            var searchRow = document.createElement("div");
            searchRow.className = "tem-toc-search-row";

            var searchWrap = document.createElement("div");
            searchWrap.className = "tem-toc-search-wrap";

            var searchInput = document.createElement("input");
            searchInput.type = "search";
            searchInput.className = "tem-toc-search";
            searchInput.placeholder = "Filter sections...";
            searchInput.setAttribute("aria-label", "Filter table of contents");

            var kbd = document.createElement("span");
            kbd.className = "tem-toc-kbd";
            kbd.setAttribute("aria-hidden", "true");
            kbd.textContent = "/";

            searchWrap.appendChild(searchInput);
            searchWrap.appendChild(kbd);

            var expandBtn = document.createElement("button");
            expandBtn.type = "button";
            expandBtn.className = "tem-toc-expand";
            expandBtn.setAttribute("aria-pressed", "false");
            expandBtn.setAttribute("aria-label", "Expand all sections");
            expandBtn.setAttribute("title", "Expand or collapse all submenus");
            expandBtn.textContent = "+";

            searchRow.appendChild(searchWrap);
            searchRow.appendChild(expandBtn);

            var matchCount = document.createElement("div");
            matchCount.className = "tem-toc-matches";
            matchCount.hidden = true;

            head.appendChild(topRow);
            head.appendChild(searchRow);
            head.appendChild(matchCount);

            /* Scrollable tree container */
            var scrollWrap = document.createElement("div");
            scrollWrap.className = "tem-toc-scroll";

            var entries = [];
            headers.forEach(function (h) {
                var item = h.querySelector(".tocify-item");
                var title = item ? (item.textContent || "").trim() : "";

                if (/^1\./.test(title)) {
                    scrollWrap.appendChild(createPhaseHeading("Data & QC"));
                } else if (/^4\./.test(title)) {
                    scrollWrap.appendChild(createPhaseHeading("Core compartments"));
                } else if (/^7\./.test(title)) {
                    scrollWrap.appendChild(createPhaseHeading("Extended morphometry"));
                } else if (/^8\./.test(title)) {
                    scrollWrap.appendChild(createPhaseHeading("Summary"));
                } else if (/^Recovery\b/i.test(title)) {
                    scrollWrap.appendChild(createPhaseHeading("Sample validation"));
                }

                var info = formatTocHeader(h, title, meta);
                entries.push({
                    header: h,
                    topItem: info.topItem,
                    code: info.code,
                    rawTitle: info.rawTitle,
                    badgeText: info.badgeText,
                    badgeClass: info.badgeClass,
                    miniBtn: null
                });
                scrollWrap.appendChild(h);
            });

            /* Bottom dock (theme toggle + collapse trigger) */
            var dock = document.createElement("div");
            dock.className = "tem-toc-dock";

            var dockThemeBtn = document.createElement("button");
            dockThemeBtn.type = "button";
            dockThemeBtn.className = "tem-dock-btn";
            registerThemeButton(dockThemeBtn);

            var dockCollapseBtn = document.createElement("button");
            dockCollapseBtn.type = "button";
            dockCollapseBtn.className = "tem-dock-btn tem-dock-collapse";
            dockCollapseBtn.textContent = "\u00ab Collapse";
            dockCollapseBtn.setAttribute("title", "Collapse sidebar to mini-rail");
            dockCollapseBtn.setAttribute("aria-expanded", "true");
            dockCollapseBtn.setAttribute("aria-controls", "TOC");

            dock.appendChild(dockThemeBtn);
            dock.appendChild(dockCollapseBtn);

            fullRail.appendChild(head);
            fullRail.appendChild(scrollWrap);
            fullRail.appendChild(dock);

            /* Collapsed 48 px mini-rail */
            var miniRail = document.createElement("div");
            miniRail.className = "tem-rail-mini";

            var miniTop = document.createElement("div");
            miniTop.className = "tem-mini-top";

            var miniExpandBtn = document.createElement("button");
            miniExpandBtn.type = "button";
            miniExpandBtn.className = "tem-rail-icon-btn tem-mini-expand";
            miniExpandBtn.setAttribute("aria-label", "Expand sidebar");
            miniExpandBtn.setAttribute("aria-expanded", "false");
            miniExpandBtn.setAttribute("aria-controls", "TOC");
            miniExpandBtn.setAttribute("title", "Expand sidebar");
            miniExpandBtn.appendChild(createRailSvg("expand"));

            var miniSearchBtn = document.createElement("button");
            miniSearchBtn.type = "button";
            miniSearchBtn.className = "tem-rail-icon-btn tem-mini-search";
            miniSearchBtn.textContent = "/";
            miniSearchBtn.setAttribute("aria-label", "Expand sidebar and filter sections");
            miniSearchBtn.setAttribute("title", "Filter sections (/)");

            miniTop.appendChild(miniExpandBtn);
            miniTop.appendChild(miniSearchBtn);

            var miniList = document.createElement("div");
            miniList.className = "tem-mini-list";

            entries.forEach(function (entry) {
                var btn = document.createElement("button");
                btn.type = "button";
                btn.className = "tem-mini-item";
                btn.textContent = entry.code;

                var fullLabel = entry.badgeText
                    ? (entry.rawTitle + " " + entry.badgeText)
                    : entry.rawTitle;
                btn.setAttribute("title", fullLabel);
                btn.setAttribute("aria-label", fullLabel);

                if (entry.badgeClass) {
                    var dot = document.createElement("span");
                    dot.className = "tem-mini-dot " + entry.badgeClass;
                    dot.setAttribute("aria-hidden", "true");
                    btn.appendChild(dot);
                }

                btn.addEventListener("click", function () {
                    if (entry.topItem) {
                        entry.topItem.click();
                    }
                    syncOpenHeaders();
                });

                entry.miniBtn = btn;
                miniList.appendChild(btn);
            });

            var miniBottom = document.createElement("div");
            miniBottom.className = "tem-mini-bottom";

            var miniThemeBtn = document.createElement("button");
            miniThemeBtn.type = "button";
            miniThemeBtn.className = "tem-rail-icon-btn tem-mini-theme";
            registerThemeIconButton(miniThemeBtn);
            miniBottom.appendChild(miniThemeBtn);

            miniRail.appendChild(miniTop);
            miniRail.appendChild(miniList);
            miniRail.appendChild(miniBottom);

            toc.innerHTML = "";
            toc.appendChild(fullRail);
            toc.appendChild(miniRail);

            var syncTimerId = 0;
            function runTableScrollSync() {
                if (typeof tableScrollSync === "function") {
                    tableScrollSync();
                }
            }

            document.body.addEventListener("transitionend", function (ev) {
                if (ev && ev.target === document.body && ev.propertyName === "padding-inline-start") {
                    runTableScrollSync();
                }
            });

            function setSidebarCollapsed(collapsed, focusMode) {
                document.body.classList.toggle("tem-sidebar-collapsed", collapsed);
                var expandedStr = collapsed ? "false" : "true";
                headCollapseBtn.setAttribute("aria-expanded", expandedStr);
                dockCollapseBtn.setAttribute("aria-expanded", expandedStr);
                miniExpandBtn.setAttribute("aria-expanded", expandedStr);

                window.requestAnimationFrame(runTableScrollSync);
                if (syncTimerId) {
                    window.clearTimeout(syncTimerId);
                }
                syncTimerId = window.setTimeout(runTableScrollSync, 240);

                if (window.innerWidth >= 768) {
                    if (focusMode === "mini" && collapsed) {
                        miniExpandBtn.focus({ preventScroll: true });
                    } else if (focusMode === "head" && !collapsed) {
                        headCollapseBtn.focus({ preventScroll: true });
                    } else if (focusMode === "search" && !collapsed) {
                        searchInput.focus({ preventScroll: true });
                        searchInput.select();
                    }
                }
            }

            headCollapseBtn.addEventListener("click", function () {
                setSidebarCollapsed(true, "mini");
            });
            dockCollapseBtn.addEventListener("click", function () {
                setSidebarCollapsed(true, "mini");
            });
            miniExpandBtn.addEventListener("click", function () {
                setSidebarCollapsed(false, "head");
            });
            miniSearchBtn.addEventListener("click", function () {
                setSidebarCollapsed(false, "search");
            });

            /* Accordion synchronized with tocify active item + mini-rail */
            function syncOpenHeaders() {
                var activeItem = scrollWrap.querySelector(".tocify-item.active");
                var activeHeader = activeItem ? activeItem.closest(".tocify-header") : headers[0];
                var searching = toc.classList.contains("is-searching");

                entries.forEach(function (entry) {
                    var isActive = entry.header === activeHeader;
                    if (!searching) {
                        entry.header.classList.toggle("is-open", isActive);
                    }
                    if (entry.miniBtn) {
                        entry.miniBtn.classList.toggle("is-active", isActive);
                        if (isActive) {
                            entry.miniBtn.setAttribute("aria-current", "location");
                            if (document.body.classList.contains("tem-sidebar-collapsed")) {
                                var btnRect = entry.miniBtn.getBoundingClientRect();
                                var listRect = miniList.getBoundingClientRect();
                                if (btnRect.top < listRect.top) {
                                    miniList.scrollTop -= (listRect.top - btnRect.top);
                                } else if (btnRect.bottom > listRect.bottom) {
                                    miniList.scrollTop += (btnRect.bottom - listRect.bottom);
                                }
                            }
                        } else {
                            entry.miniBtn.removeAttribute("aria-current");
                        }
                    }
                });
            }

            syncOpenHeaders();

            if (typeof MutationObserver === "function") {
                var activeObs = new MutationObserver(function () {
                    syncOpenHeaders();
                });
                activeObs.observe(scrollWrap, {
                    attributes: true,
                    attributeFilter: ["class"],
                    subtree: true
                });
            }

            headers.forEach(function (h) {
                var topItem = h.querySelector(".tocify-item");
                if (topItem) {
                    topItem.addEventListener("click", function () {
                        headers.forEach(function (other) {
                            other.classList.toggle("is-open", other === h);
                        });
                    });
                }
            });

            /* Expand-all toggle */
            expandBtn.addEventListener("click", function () {
                var on = !toc.classList.contains("is-expand-all");
                toc.classList.toggle("is-expand-all", on);
                expandBtn.setAttribute("aria-pressed", on ? "true" : "false");
                expandBtn.textContent = on ? "\u2212" : "+";
            });

            /* Instant filter */
            function applySearch() {
                var q = (searchInput.value || "").trim().toLowerCase();
                if (!q) {
                    toc.classList.remove("is-searching");
                    matchCount.hidden = true;
                    headers.forEach(function (h) {
                        h.classList.remove("is-dimmed");
                        var items = h.querySelectorAll(".tocify-item");
                        for (var i = 0; i < items.length; i++) {
                            items[i].classList.remove("is-dimmed");
                        }
                    });
                    syncOpenHeaders();
                    return;
                }

                toc.classList.add("is-searching");
                var totalMatches = 0;
                headers.forEach(function (h) {
                    var items = Array.prototype.slice.call(h.querySelectorAll(".tocify-item"));
                    var topItem = items[0] || null;
                    var topMatch = topItem ? (topItem.textContent || "").toLowerCase().indexOf(q) !== -1 : false;
                    var subMatches = 0;

                    for (var i = 0; i < items.length; i++) {
                        var item = items[i];
                        var isMatch = (item.textContent || "").toLowerCase().indexOf(q) !== -1;
                        if (i > 0 && isMatch) {
                            subMatches += 1;
                        }
                        if (isMatch) {
                            totalMatches += 1;
                        }
                        item.classList.toggle("is-dimmed", !isMatch && !(i > 0 && topMatch));
                    }

                    var anyMatch = topMatch || subMatches > 0;
                    h.classList.toggle("is-dimmed", !anyMatch);
                    h.classList.toggle("is-open", subMatches > 0 || topMatch);
                });

                matchCount.textContent = String(totalMatches) + (totalMatches === 1 ? " match" : " matches");
                matchCount.hidden = false;
            }

            searchInput.addEventListener("input", applySearch);
            searchInput.addEventListener("keydown", function (ev) {
                if (ev.key === "Escape") {
                    if (searchInput.value) {
                        searchInput.value = "";
                        applySearch();
                    } else {
                        searchInput.blur();
                    }
                }
            });

            document.addEventListener("keydown", function (ev) {
                if (ev.key !== "/" || ev.ctrlKey || ev.metaKey || ev.altKey) {
                    return;
                }
                if (document.querySelector("dialog.tem-lightbox[open]")) {
                    return;
                }
                var active = document.activeElement;
                var tag = active && active.tagName ? active.tagName.toUpperCase() : "";
                if (tag === "INPUT" || tag === "TEXTAREA" || tag === "SELECT") {
                    return;
                }
                ev.preventDefault();
                if (document.body.classList.contains("tem-sidebar-collapsed")) {
                    setSidebarCollapsed(false, "search");
                } else {
                    searchInput.focus();
                    searchInput.select();
                }
            });

            return true;
        }

        if (buildHud()) {
            return;
        }

        if (typeof MutationObserver === "function") {
            var initObs = new MutationObserver(function () {
                if (buildHud()) {
                    initObs.disconnect();
                }
            });
            initObs.observe(toc, { childList: true, subtree: true });
        }
        window.setTimeout(buildHud, 120);
        window.setTimeout(buildHud, 500);
    }

    function findHeadingFor(el) {
        var container = el.closest(".section") || el.parentElement;
        while (container) {
            var h = container.querySelector("h2, h3, h1");
            if (h && h.textContent) {
                return h.textContent.trim().replace(/\s+/g, " ");
            }
            container = container.parentElement;
        }
        return "Figure";
    }

    function findCaptionFor(el) {
        var figureWrap = el.closest(".figure, figure");
        if (figureWrap) {
            var figCap = figureWrap.querySelector(".caption, figcaption");
            if (figCap && figCap.textContent) {
                var figCapTxt = figCap.textContent.replace(/\s+/g, " ").trim();
                if (figCapTxt) {
                    return figCapTxt;
                }
            }
        }
        var anchor = figureWrap || el.closest("p") || el;
        var next = anchor.nextElementSibling;
        if (next && next.tagName === "P" && next.textContent) {
            var nextTxt = next.textContent.replace(/\s+/g, " ").trim();
            var nextLead = next.querySelector("em, strong");
            var leadTxt = nextLead && nextLead.textContent ? nextLead.textContent.replace(/\s+/g, " ").trim() : "";
            var leadStarts = leadTxt && nextTxt.indexOf(leadTxt) === 0 && /^(Figure|Table)\b/i.test(leadTxt);
            if (/^(Figure|Table)\s+\d/i.test(nextTxt) || leadStarts) {
                return nextTxt;
            }
        }
        var prev = anchor.previousElementSibling;
        if (prev && prev.tagName === "P" && !prev.closest(".box") && prev.textContent) {
            var prevTxt = prev.textContent.replace(/\s+/g, " ").trim();
            if (prevTxt) {
                return prevTxt;
            }
        }
        return "";
    }

    function wrapFigurePlate(imgEl, heading, onZoom) {
        if (imgEl.closest(".tem-plate-frame")) {
            return null;
        }

        var frame = document.createElement("div");
        frame.className = "tem-plate-frame";

        var bar = document.createElement("div");
        bar.className = "tem-plate-bar";

        var titleSpan = document.createElement("span");
        titleSpan.className = "tem-plate-title";
        titleSpan.textContent = heading;

        var zoomBtn = document.createElement("button");
        zoomBtn.type = "button";
        zoomBtn.className = "tem-plate-zoom";
        zoomBtn.textContent = "ZOOM [\u2197]";
        zoomBtn.setAttribute("aria-label", "Zoom " + heading);
        zoomBtn.addEventListener("click", onZoom);

        bar.appendChild(titleSpan);
        bar.appendChild(zoomBtn);

        var canvas = document.createElement("div");
        canvas.className = "tem-plate-canvas";

        var parent = imgEl.parentElement;
        var onlyChildInP = parent && parent.tagName === "P" && parent.children.length === 1 && !(parent.textContent || "").trim();
        if (onlyChildInP && parent.parentElement) {
            parent.parentElement.insertBefore(frame, parent);
            canvas.appendChild(imgEl);
            parent.parentElement.removeChild(parent);
        } else if (parent) {
            parent.insertBefore(frame, imgEl);
            canvas.appendChild(imgEl);
        }

        frame.appendChild(bar);
        frame.appendChild(canvas);
        return zoomBtn;
    }

    function deriveFigureTitle(caption, fallbackHeading) {
        if (caption) {
            var clean = caption.replace(/\s+/g, " ").trim();
            var m = clean.match(/^(Figure\s+\d+(?:\.\d+)?)\.\s*(.+)$/);
            if (m) {
                var label = m[1];
                var rest = m[2].trim();
                var splitIdx = rest.search(/\.\s+[A-Z]/);
                var lead = splitIdx >= 0 ? rest.slice(0, splitIdx) : rest.replace(/\.$/, "");
                lead = lead.trim();
                return lead ? (label + " \u2014 " + lead) : label;
            }
        }
        return fallbackHeading;
    }

    function initLightbox() {
        var contentRoot = document.querySelector(".toc-content") || document.querySelector(".main-container") || document.body;
        var rawImgs = contentRoot.querySelectorAll("p > img, .figure img, img.tem-zoomable");
        var targets = [];
        for (var i = 0; i < rawImgs.length; i++) {
            var img = rawImgs[i];
            if (!img.closest("#TOC") && !img.closest(".tem-hero") && !img.closest(".tem-lightbox")) {
                targets.push(img);
            }
        }
        if (targets.length === 0) {
            return;
        }

        var targetMeta = targets.map(function (imgEl) {
            var caption = findCaptionFor(imgEl);
            return {
                heading: deriveFigureTitle(caption, findHeadingFor(imgEl)),
                caption: caption
            };
        });

        /* Native <dialog> lightbox (browser manages inertness, Esc, backdrop, focus return) */
        var modal = document.createElement("dialog");
        modal.className = "tem-lightbox";
        modal.setAttribute("closedby", "any");
        modal.setAttribute("aria-labelledby", "tem-lightbox-title");

        var header = document.createElement("div");
        header.className = "tem-lightbox-header";

        var titleEl = document.createElement("h1");
        titleEl.id = "tem-lightbox-title";
        titleEl.className = "tem-lightbox-title";
        titleEl.textContent = "Figure";

        var controls = document.createElement("div");
        controls.className = "tem-lightbox-controls";

        var prevBtn = document.createElement("button");
        prevBtn.type = "button";
        prevBtn.className = "tem-lightbox-nav";
        prevBtn.setAttribute("aria-label", "Previous figure");
        prevBtn.textContent = "\u2190 Prev";

        var counterEl = document.createElement("span");
        counterEl.className = "tem-lightbox-counter";
        counterEl.textContent = "1 / " + String(targets.length);

        var nextBtn = document.createElement("button");
        nextBtn.type = "button";
        nextBtn.className = "tem-lightbox-nav";
        nextBtn.setAttribute("aria-label", "Next figure");
        nextBtn.textContent = "Next \u2192";

        var closeBtn = document.createElement("button");
        closeBtn.type = "button";
        closeBtn.className = "tem-lightbox-close";
        closeBtn.setAttribute("aria-label", "Close figure preview");
        closeBtn.setAttribute("autofocus", "");
        closeBtn.textContent = "Close [Esc]";

        controls.appendChild(prevBtn);
        controls.appendChild(counterEl);
        controls.appendChild(nextBtn);
        controls.appendChild(closeBtn);

        header.appendChild(titleEl);
        header.appendChild(controls);

        var body = document.createElement("div");
        body.className = "tem-lightbox-body";

        var zoomImg = document.createElement("img");
        zoomImg.alt = "";
        body.appendChild(zoomImg);

        var capEl = document.createElement("p");
        capEl.className = "tem-lightbox-caption";

        modal.appendChild(header);
        modal.appendChild(body);
        modal.appendChild(capEl);
        document.body.appendChild(modal);

        var currentIndex = 0;

        function showIndex(idx) {
            currentIndex = (idx + targets.length) % targets.length;
            var imgEl = targets[currentIndex];
            var meta = targetMeta[currentIndex];
            titleEl.textContent = meta.heading;
            counterEl.textContent = String(currentIndex + 1) + " / " + String(targets.length);
            zoomImg.src = imgEl.currentSrc || imgEl.src;
            zoomImg.alt = imgEl.alt || meta.heading;
            capEl.textContent = meta.caption;
            capEl.hidden = !meta.caption;
            prevBtn.disabled = targets.length <= 1;
            nextBtn.disabled = targets.length <= 1;
        }

        function openModal(idx) {
            showIndex(idx);
            if (typeof modal.showModal === "function") {
                if (!modal.open) {
                    modal.showModal();
                }
            } else {
                modal.setAttribute("open", "");
            }
            closeBtn.focus();
        }

        function closeModal() {
            if (typeof modal.close === "function") {
                if (modal.open) {
                    modal.close();
                }
            } else {
                modal.removeAttribute("open");
            }
        }

        prevBtn.addEventListener("click", function () {
            showIndex(currentIndex - 1);
        });
        nextBtn.addEventListener("click", function () {
            showIndex(currentIndex + 1);
        });
        closeBtn.addEventListener("click", closeModal);

        /* Light-dismiss fallback where <dialog closedby="any"> is unsupported */
        if (typeof HTMLDialogElement !== "undefined" && !("closedBy" in HTMLDialogElement.prototype)) {
            var pressedOutside = false;
            var isOutside = function (ev) {
                var r = modal.getBoundingClientRect();
                return ev.clientX < r.left || ev.clientX > r.right || ev.clientY < r.top || ev.clientY > r.bottom;
            };
            modal.addEventListener("pointerdown", function (ev) {
                pressedOutside = isOutside(ev);
            });
            modal.addEventListener("pointerup", function (ev) {
                if (pressedOutside && isOutside(ev)) {
                    closeModal();
                }
                pressedOutside = false;
            });
        }

        document.addEventListener("keydown", function (ev) {
            if (!modal.open) {
                return;
            }
            if (ev.key === "ArrowLeft" && targets.length > 1) {
                ev.preventDefault();
                showIndex(currentIndex - 1);
            } else if (ev.key === "ArrowRight" && targets.length > 1) {
                ev.preventDefault();
                showIndex(currentIndex + 1);
            }
        });

        targets.forEach(function (imgEl, idx) {
            var heading = targetMeta[idx].heading;
            wrapFigurePlate(imgEl, heading, function () {
                openModal(idx);
            });
            imgEl.classList.add("tem-zoomable");
            imgEl.setAttribute("tabindex", "0");
            imgEl.setAttribute("role", "button");
            if (!imgEl.getAttribute("aria-label")) {
                imgEl.setAttribute("aria-label", "Enlarge " + heading);
            }
            imgEl.addEventListener("click", function () {
                openModal(idx);
            });
            imgEl.addEventListener("keydown", function (ev) {
                if (ev.key === "Enter" || ev.key === " ") {
                    ev.preventDefault();
                    openModal(idx);
                }
            });
        });
    }

    function ready(fn) {
        if (document.readyState === "loading") {
            document.addEventListener("DOMContentLoaded", fn);
        } else {
            fn();
        }
    }

    initTheme();
    ready(function () {
        initProgressBar();
        enhanceCallouts();
        enhanceCheckTables();
        enhanceTableScroll();
        initHudSidebar();
        initLightbox();
    });
})();

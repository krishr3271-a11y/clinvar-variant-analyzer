package org.vcfanalyzer;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.time.LocalDateTime;
import java.time.format.DateTimeFormatter;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.OptionalDouble;

/** Writes a single self-contained HTML report: no external CSS, JS or fonts. */
public final class HtmlReportWriter {

    /** Facts about the run that are not statistics. */
    public record RunInfo(String inputName, Map<String, String> vcfMeta, long scanned, long matched,
                          long malformed, List<String> filters) {
    }

    private final StringBuilder h = new StringBuilder(1 << 16);

    public static void write(Path path, String title, RunInfo run, SummaryStats stats,
                             List<Variant> rows, CliOptions o) throws IOException {
        HtmlReportWriter w = new HtmlReportWriter();
        w.render(title, run, stats, rows, o);
        Path parent = path.toAbsolutePath().getParent();
        if (parent != null) {
            Files.createDirectories(parent);
        }
        Files.writeString(path, w.h, StandardCharsets.UTF_8);
    }

    private void render(String title, RunInfo run, SummaryStats s, List<Variant> rows, CliOptions o) {
        h.append("<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n")
                .append("<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n")
                .append("<title>").append(esc(title)).append("</title>\n<style>").append(CSS).append("</style>\n")
                .append("</head>\n<body>\n<main>\n");

        // Header
        h.append("<header><h1>").append(esc(title)).append("</h1>\n<p class=\"meta\">");
        h.append("Source: <code>").append(esc(run.inputName())).append("</code>");
        String fileDate = run.vcfMeta().get("fileDate");
        if (fileDate != null) {
            h.append(" · Release date: ").append(esc(fileDate));
        }
        String reference = run.vcfMeta().get("reference");
        if (reference != null) {
            h.append(" · Reference: ").append(esc(reference));
        }
        h.append(" · Generated ").append(LocalDateTime.now().format(DateTimeFormatter.ofPattern("yyyy-MM-dd HH:mm")));
        h.append("</p>\n");
        h.append("<p class=\"filters\">");
        if (run.filters().isEmpty()) {
            h.append("<span class=\"chip\">No filters: all records</span>");
        } else {
            for (String f : run.filters()) {
                h.append("<span class=\"chip\">").append(esc(f)).append("</span>");
            }
        }
        h.append("</p></header>\n");

        // Headline numbers
        h.append("<section class=\"kpis\">\n");
        kpi("Records matched", num(run.matched()), "of " + num(run.scanned()) + " scanned");
        kpi("SNVs", num(s.snvs()), pct(s.snvs(), s.alleles()) + " of alleles");
        kpi("Indels", num(s.indels()), pct(s.indels(), s.alleles()) + " of alleles");
        kpi("Ti/Tv ratio", SummaryStats.fmt(s.tiTvRatio(), 2),
                num(s.transitions()) + " Ti · " + num(s.transversions()) + " Tv");
        h.append("</section>\n");

        if (run.matched() == 0) {
            h.append("<section><p class=\"empty\">No records matched the filters.</p></section>\n");
            h.append("</main>\n</body>\n</html>\n");
            return;
        }

        h.append("<div class=\"grid\">\n");
        // Variant types
        List<Map.Entry<String, Long>> typeRows = new ArrayList<>();
        for (VariantType t : VariantType.values()) {
            if (s.count(t) > 0) {
                typeRows.add(Map.entry(t.label(), s.count(t)));
            }
        }
        barTable("Variant types", "Counted per ALT allele.", typeRows, s.alleles());

        if (s.hasClinVarAnnotations()) {
            barTable("Clinical significance", "ClinVar CLNSIG, headline classification.",
                    s.significance().top(o.top), s.records());
        }

        List<Map.Entry<String, Long>> afRows = new ArrayList<>(s.afDistribution().entrySet());
        barTable("Allele frequency", "Population AF (" + esc(String.join(", ", o.afFields))
                + ", first present). Mean AF where known: " + SummaryStats.fmt(s.meanAf(), 5) + ".",
                afRows, s.alleles());

        barTable("Top genes", "Records per gene; a record in two genes counts for both.",
                s.genes().top(o.top), s.records());

        if (s.consequences().distinct() > 0) {
            barTable("Molecular consequence", "ClinVar MC field.", s.consequences().top(o.top), s.records());
        }

        if (s.hasClinVarAnnotations()) {
            long[] stars = s.reviewStars();
            List<Map.Entry<String, Long>> starRows = new ArrayList<>();
            String[] names = {"0 – no assertion criteria", "1 – single submitter / conflicting",
                    "2 – multiple submitters, no conflicts", "3 – expert panel", "4 – practice guideline"};
            long total = 0;
            for (int i = stars.length - 1; i >= 0; i--) {
                starRows.add(Map.entry(names[i], stars[i]));
                total += stars[i];
            }
            barTable("Review status", "ClinVar gold stars: how well supported the classification is.",
                    starRows, total);
        }

        if (s.substitutions().distinct() > 0) {
            barTable("SNV substitutions", "Transitions are A↔G and C↔T; all others are transversions.",
                    s.substitutions().top(12), s.transitions() + s.transversions());
        }

        if (s.chromosomes().distinct() > 1) {
            barTable("Chromosomes", null, s.chromosomes().sortedBy(SummaryStats.CHROM_ORDER), s.records());
        }
        h.append("</div>\n");

        variantTable(rows, run.matched(), o);

        if (run.malformed() > 0) {
            h.append("<p class=\"note\">").append(num(run.malformed()))
                    .append(" malformed lines were skipped while reading the input.</p>\n");
        }
        h.append("<footer>Made with vcf-analyzer. Classifications come from the submitted data; ")
                .append("they are not a clinical interpretation.</footer>\n");
        h.append("</main>\n<script>").append(JS).append("</script>\n</body>\n</html>\n");
    }

    private void kpi(String label, String value, String sub) {
        h.append("<div class=\"kpi\"><div class=\"label\">").append(esc(label))
                .append("</div><div class=\"value\">").append(esc(value))
                .append("</div><div class=\"sub\">").append(esc(sub)).append("</div></div>\n");
    }

    private void barTable(String title, String caption, List<Map.Entry<String, Long>> rows, long total) {
        long max = 1;
        for (Map.Entry<String, Long> e : rows) {
            max = Math.max(max, e.getValue());
        }
        h.append("<section class=\"card\"><h2>").append(esc(title)).append("</h2>\n");
        if (caption != null) {
            h.append("<p class=\"caption\">").append(caption).append("</p>\n");
        }
        h.append("<table class=\"bars\"><tbody>\n");
        for (Map.Entry<String, Long> e : rows) {
            double w = 100.0 * e.getValue() / max;
            h.append("<tr><th scope=\"row\">").append(esc(e.getKey().replace('_', ' '))).append("</th>")
                    .append("<td class=\"bar\"><span style=\"width:")
                    .append(String.format(Locale.ROOT, "%.1f", w)).append("%\"></span></td>")
                    .append("<td class=\"n\">").append(num(e.getValue())).append("</td>")
                    .append("<td class=\"p\">").append(pct(e.getValue(), total)).append("</td></tr>\n");
        }
        h.append("</tbody></table></section>\n");
    }

    private void variantTable(List<Variant> rows, long matched, CliOptions o) {
        h.append("<section class=\"card wide\"><div class=\"tablehead\"><h2>Variants</h2>")
                .append("<input id=\"q\" type=\"search\" placeholder=\"Filter rows…\" aria-label=\"Filter rows\">")
                .append("</div>\n");
        if (rows.size() < matched) {
            h.append("<p class=\"caption\">Showing the first ").append(num(rows.size())).append(" of ")
                    .append(num(matched)).append(" records. The CSV output has all of them ")
                    .append("(or raise <code>--max-html-rows</code>).</p>\n");
        }
        h.append("<div class=\"scroll\"><table id=\"variants\" class=\"data\"><thead><tr>")
                .append("<th>Location</th><th>Gene</th><th>Change</th><th>Type</th><th>Significance</th>")
                .append("<th>Stars</th><th>Consequence</th><th>Condition</th><th>AF</th><th>ID</th>")
                .append("</tr></thead><tbody>\n");
        for (Variant v : rows) {
            String clnsig = v.clinicalSignificance();
            int stars = ClinVarTerms.reviewStars(v.reviewStatus());
            List<String> alts = v.alts().isEmpty() ? List.of(".") : v.alts();
            for (int i = 0; i < alts.size(); i++) {
                String alt = alts.get(i);
                OptionalDouble af = v.alleleFrequency(i, o.afFields);
                h.append("<tr>");
                cell(v.chrom() + ":" + String.format(Locale.ROOT, "%,d", v.pos()), "mono nowrap");
                cell(String.join(", ", v.genes()), "nowrap");
                h.append("<td class=\"mono\" title=\"").append(esc(v.ref() + ">" + alt)).append("\">")
                        .append(esc(shorten(v.ref()) + ">" + shorten(alt))).append("</td>");
                cell(VariantType.classify(v.ref(), alt).label(), "nowrap");
                h.append("<td><span class=\"sig ").append(sigClass(clnsig)).append("\">")
                        .append(esc(clnsig == null ? "" : clnsig.replace('_', ' ').replace("/", " / ")))
                        .append("</span></td>");
                h.append("<td class=\"stars\" title=\"")
                        .append(esc(v.reviewStatus() == null ? "" : v.reviewStatus().replace('_', ' ')))
                        .append("\">").append(clnsig == null ? "" : "★".repeat(stars) + "☆".repeat(4 - stars))
                        .append("</td>");
                cell(String.join(", ", v.molecularConsequences()).replace('_', ' '), "");
                cell(v.condition(), "cond");
                cell(af.isPresent() ? String.format(Locale.ROOT, "%.4g", af.getAsDouble()) : "–", "num");
                h.append("<td class=\"nowrap\">").append(idLink(v)).append("</td>");
                h.append("</tr>\n");
            }
        }
        h.append("</tbody></table></div></section>\n");
    }

    private void cell(String text, String cls) {
        h.append("<td");
        if (!cls.isEmpty()) {
            h.append(" class=\"").append(cls).append('"');
        }
        h.append('>').append(esc(text)).append("</td>");
    }

    /** Link ClinVar VariationIDs and rsIDs to their public NCBI pages. */
    private static String idLink(Variant v) {
        StringBuilder sb = new StringBuilder();
        boolean clinvarId = v.clinicalSignificance() != null && v.id().chars().allMatch(Character::isDigit)
                && !v.id().isEmpty();
        if (clinvarId) {
            sb.append("<a href=\"https://www.ncbi.nlm.nih.gov/clinvar/variation/").append(v.id())
                    .append("/\" target=\"_blank\" rel=\"noopener\">VCV").append(v.id()).append("</a>");
        } else if (!".".equals(v.id())) {
            sb.append(esc(v.id()));
        }
        String rs = v.rsId();
        if (!rs.isEmpty() && !rs.equals(v.id())) {
            if (sb.length() > 0) {
                sb.append("<br>");
            }
            sb.append("<a href=\"https://www.ncbi.nlm.nih.gov/snp/").append(esc(rs))
                    .append("\" target=\"_blank\" rel=\"noopener\">").append(esc(rs)).append("</a>");
        }
        return sb.toString();
    }

    private static String sigClass(String clnsig) {
        if (clnsig == null) {
            return "none";
        }
        String s = clnsig.toLowerCase(Locale.ROOT);
        if (s.startsWith("conflicting")) {
            return "conf";
        }
        if (s.startsWith("pathogenic") || s.startsWith("likely_pathogenic")) {
            return "path";
        }
        if (s.startsWith("benign") || s.startsWith("likely_benign")) {
            return "ben";
        }
        if (s.startsWith("uncertain")) {
            return "vus";
        }
        return "other";
    }

    private static String shorten(String allele) {
        return allele.length() <= 12 ? allele : allele.substring(0, 5) + "…" + "(" + allele.length() + "bp)";
    }

    private static String num(long n) {
        return String.format(Locale.ROOT, "%,d", n);
    }

    private static String pct(long part, long whole) {
        return whole == 0 ? "–" : String.format(Locale.ROOT, "%.1f%%", 100.0 * part / whole);
    }

    static String esc(String s) {
        if (s == null) {
            return "";
        }
        StringBuilder sb = new StringBuilder(s.length() + 16);
        for (int i = 0; i < s.length(); i++) {
            char c = s.charAt(i);
            switch (c) {
                case '&' -> sb.append("&amp;");
                case '<' -> sb.append("&lt;");
                case '>' -> sb.append("&gt;");
                case '"' -> sb.append("&quot;");
                case '\'' -> sb.append("&#39;");
                default -> sb.append(c);
            }
        }
        return sb.toString();
    }

    private static final String CSS = """
            :root{--bg:#f7f7f5;--card:#fff;--ink:#1d1d1f;--muted:#6b6b70;--line:#e4e4e0;--bar:#3b6ea8;
              --path:#b3261e;--path-bg:#fbe9e7;--ben:#1e6b3a;--ben-bg:#e6f4ea;--vus:#7a5a00;--vus-bg:#fff4d6;
              --conf:#6a3d9a;--conf-bg:#f1e8fb}
            @media (prefers-color-scheme:dark){:root{--bg:#141416;--card:#1e1e21;--ink:#ececef;--muted:#9a9aa2;
              --line:#323238;--bar:#6c9bd2;--path:#ff8a80;--path-bg:#3b1b19;--ben:#81c995;--ben-bg:#16301f;
              --vus:#f2c94c;--vus-bg:#352c10;--conf:#c9a7f0;--conf-bg:#2b2138}}
            *{box-sizing:border-box}
            body{margin:0;background:var(--bg);color:var(--ink);
              font:14px/1.5 -apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif}
            main{max-width:1200px;margin:0 auto;padding:32px 24px 48px}
            h1{font-size:26px;margin:0 0 6px;letter-spacing:-.01em}
            h2{font-size:15px;margin:0 0 4px}
            code{font-family:ui-monospace,SFMono-Regular,Menlo,monospace;font-size:12.5px}
            .meta,.caption,.note,footer{color:var(--muted)}
            .meta{margin:0 0 10px}.caption{margin:0 0 10px;font-size:12.5px}
            .chip{display:inline-block;border:1px solid var(--line);background:var(--card);border-radius:999px;
              padding:2px 10px;margin:0 6px 6px 0;font-size:12.5px}
            .kpis{display:grid;grid-template-columns:repeat(auto-fit,minmax(200px,1fr));gap:12px;margin:18px 0}
            .kpi,.card{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:16px}
            .kpi .label{color:var(--muted);font-size:12.5px}
            .kpi .value{font-size:28px;font-weight:600;font-variant-numeric:tabular-nums;line-height:1.2}
            .kpi .sub{color:var(--muted);font-size:12px}
            .grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(340px,1fr));gap:12px}
            .wide{margin-top:12px}
            table{border-collapse:collapse;width:100%}
            .bars th{text-align:left;font-weight:400;padding:3px 8px 3px 0;width:42%;
              overflow-wrap:anywhere}
            .bars td{padding:3px 0}
            .bars .bar span{display:block;height:10px;background:var(--bar);border-radius:2px;min-width:1px}
            .bars .n,.bars .p{text-align:right;font-variant-numeric:tabular-nums;padding-left:8px;white-space:nowrap}
            .bars .p{color:var(--muted);width:52px}
            .tablehead{display:flex;justify-content:space-between;align-items:center;gap:12px;margin-bottom:8px}
            #q{border:1px solid var(--line);background:var(--bg);color:var(--ink);border-radius:6px;
              padding:6px 10px;width:240px;font:inherit}
            .scroll{overflow:auto;max-height:70vh;border-top:1px solid var(--line)}
            .data th{position:sticky;top:0;background:var(--card);text-align:left;font-size:12px;
              color:var(--muted);font-weight:600;padding:8px;border-bottom:1px solid var(--line);cursor:pointer;
              white-space:nowrap}
            .data td{padding:6px 8px;border-bottom:1px solid var(--line);vertical-align:top;font-size:13px}
            .mono{font-family:ui-monospace,SFMono-Regular,Menlo,monospace;font-size:12px}
            .nowrap{white-space:nowrap}.num{text-align:right;font-variant-numeric:tabular-nums}
            .cond{min-width:220px;color:var(--muted)}
            .stars{color:#d49b00;white-space:nowrap;letter-spacing:1px}
            .sig{display:inline-block;padding:1px 8px;border-radius:999px;font-size:12px;white-space:nowrap}
            .sig.path{color:var(--path);background:var(--path-bg)}.sig.ben{color:var(--ben);background:var(--ben-bg)}
            .sig.vus{color:var(--vus);background:var(--vus-bg)}.sig.conf{color:var(--conf);background:var(--conf-bg)}
            .sig.other{border:1px solid var(--line)}
            a{color:var(--bar)}
            .empty{background:var(--card);border:1px dashed var(--line);border-radius:10px;padding:24px;
              text-align:center;color:var(--muted)}
            footer{margin-top:24px;font-size:12px}
            """;

    /** Row search and click-to-sort for the variant table. */
    private static final String JS = """
            (function(){
              var t=document.getElementById('variants');if(!t)return;
              var body=t.tBodies[0];
              document.getElementById('q').addEventListener('input',function(e){
                var q=e.target.value.toLowerCase();
                for(var r of body.rows){r.style.display=r.textContent.toLowerCase().indexOf(q)>=0?'':'none';}
              });
              t.tHead.querySelectorAll('th').forEach(function(th,i){
                var asc=true;
                th.addEventListener('click',function(){
                  var rows=Array.from(body.rows);
                  rows.sort(function(a,b){
                    var x=a.cells[i].textContent,y=b.cells[i].textContent;
                    var nx=parseFloat(x.replace(/[^0-9.eE-]/g,'')),ny=parseFloat(y.replace(/[^0-9.eE-]/g,''));
                    var c=(i===8&&!isNaN(nx)&&!isNaN(ny))?nx-ny:x.localeCompare(y,undefined,{numeric:true});
                    return asc?c:-c;
                  });
                  asc=!asc;rows.forEach(function(r){body.appendChild(r);});
                });
              });
            })();
            """;
}

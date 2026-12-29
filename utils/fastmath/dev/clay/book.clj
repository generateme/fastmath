(ns fastmath.dev.clay.book
  "Devices of the fastmath book chapters, one helper per device of the style contract (Obsidian
  `Topics/Fastmath/Book/Style Contract`): the \"Defined functions\" callout, examples, warnings, possible issues,
  margin notes, tabs, parameter tables and tables. Definitions are plain text of the chapter.

  A page starts with [[chapter!]], which names its namespaces; each [[defined-functions]] call names the home topic of
  its functions. [[fastmath.dev.clay.homes]] reads these calls from the page sources (links across pages, coverage),
  [[fastmath.dev.clay.reference/reference]] groups the page's reference by them. Markdown arguments are strings: LaTeX needs doubled
  backslashes (`\"$\\\\alpha$\"`). Lists in markdown are written as lists, not as sentences joined with commas or
  semicolons."
  (:require [clojure.string :as str]
            [scicloj.kindly.v4.kind :as kind]
            [scicloj.kindly.v4.api :as kindly]
            [fastmath.core :as m]
            [fastmath.dev.clay.homes :as homes]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

;; pages

(def ^:private started-page (atom nil))

(defn chapter!
  "Starts a page documenting the namespaces `ns-syms` (the first one - the default of unqualified symbols): requires
  them and records the page (the namespace evaluating this call). Returns a hidden value. Home topics come from the
  page sources, see [[fastmath.dev.clay.homes]]."
  [& ns-syms]
  (run! require ns-syms)
  (reset! started-page {:ns (ns-name *ns*) :namespaces (vec ns-syms)})
  (kind/hidden nil))

(defn current-page
  "The current page as [[fastmath.dev.clay.homes/page]] reads it; throws when [[chapter!]] was not called."
  []
  (homes/page (:ns (or @started-page (throw (ex-info "No chapter started, call `chapter!` first" {}))))))

;; links

(defn- heading-anchor
  "The id Quarto gives the section of `heading`: lower case, punctuation removed, spaces as hyphens."
  [heading]
  (-> (str/lower-case heading)
      (str/replace #"[^\p{L}\p{N}\s_-]" "")
      (str/trim)
      (str/replace #"\s+" "-")))

(defn see
  "A markdown link to the page `path` (a chapter of `clay/chapters.edn`, e.g. `\"interpolation/overview.clj\"`) or to
  its section `heading`, with the text `label` (default: the heading, or the page path). Within the current page the
  link is `#anchor`. For strings of the devices (warnings, parameters, tables); prose in comments writes the same
  markdown link by hand. An unknown page throws."
  ([path] (see path nil nil))
  ([path heading] (see path heading nil))
  ([path heading label]
   (when-not (some #(= path (:path %)) (homes/pages))
     (throw (ex-info (str "No chapter " path " in clay/chapters.edn") {:path path})))
   (let [current (:path (current-page))
         file (when (not= path current) (homes/html-file path))]
     (str "[" (or label heading path) "](" file (when heading (str "#" (heading-anchor heading))) ")"))))

;; devices

(defn- callout-md
  ([kind title body] (callout-md kind title body nil))
  ([kind title body extra]
   (str "::: {.callout-" kind (when extra (str " " extra)) " title=\"" title "\"}\n" body "\n:::")))

(defn- function-links
  [homes from-path entries]
  (str/join "\n" (map (fn [{:keys [sym written]}] (str "- [`" written "`](" (homes/href homes sym from-path) ")"))
                      entries)))

(defn defined-functions
  "The callout \"Defined functions\" of a topic as a list of links to the reference entries; the topic is the home
  topic of the functions (read from the page source by [[fastmath.dev.clay.homes]]).

  `functions` - a vector of symbols (unqualified ones of the default namespace of [[chapter!]], or qualified by an
  alias of the page), or, for a long list, a vector of `[group-label symbols]` pairs shown side by side (at most 4
  columns). A symbol that is not a public var, or that has another home topic, throws."
  [topic functions]
  (let [{:keys [path topics]} (current-page)
        homes (homes/homes)
        entries (into {} (map (juxt :written identity)) (second (first (filter #(= topic (first %)) topics))))
        entry (fn [s]
                (let [{:keys [sym] :as e} (or (entries s)
                                              (throw (ex-info (str "`" s "` is not in the page source of \"" topic "\"")
                                                              {:topic topic :symbol s})))]
                  (when-not (some-> (find-ns (symbol (namespace sym))) ns-publics (contains? (symbol (name sym))))
                    (throw (ex-info (str "`" sym "` is not a public var") {:topic topic :symbol sym})))
                  e))
        entries-of (fn [syms] (mapv entry syms))
        grouped? (vector? (first functions))]
    (kindly/hide-code
     (kind/md (callout-md "tip" "Defined functions"
                          (if grouped?
                            (str "::: {layout-ncol=" (min 4 (count functions)) "}\n"
                                 (str/join "\n\n" (map (fn [[label group]]
                                                         (str "::: {}\n**" label "**\n\n"
                                                              (function-links homes path (entries-of group)) "\n:::"))
                                                       functions))
                                 "\n:::")
                            (function-links homes path (entries-of functions))))))))

(defn printable
  "The value as [[examples]] prints it: a Java array as a sequence of its elements, anything else as it is."
  [v]
  (if (and (some? v) (.isArray (class v))) (seq v) v))

(defmacro examples
  "The callout \"Examples\": each form followed by `;; =>` and its printed value (a Java array as a sequence), code
  hidden. Only short calls
  belong here; compound computations are separate forms of the chapter. A `#(...)` form prints as `fn*`, so write
  `(fn [...] ...)` instead."
  [& forms]
  `(kind/fragment
    [(kind/md "::: {.callout-note title=\"Examples\"}")
     (->> (map (fn [form# value#] (str form# " ;; => " (pr-str (printable value#))))
               ~(mapv (fn [form] `'~form) forms)
               ~(vec forms))
          (str/join "\n")
          kind/code
          kindly/hide-code)
     (kind/md ":::")]))

(defn warning
  "The warning callout: behaviour that surprises (a convention, an exception, a type rule), `body` in markdown."
  [title body]
  (kindly/hide-code (kind/md (callout-md "warning" title body))))

(defmacro possible-issue
  "The callout \"Possible issue\": a numerical limit with a reproducible case, always visible. `items` are markdown
  strings and kindly values (charts, examples) in order."
  [title & items]
  `(kind/fragment
    (concat [(kind/md ~(str "::: {.callout-important title=\"Possible issue: " title "\"}"))]
            (map (fn [item#] (if (string? item#) (kind/md item#) item#)) ~(vec items))
            [(kind/md ":::")])))

(defn margin
  "A margin note: references (DLMF equation numbers) and see-also links, `body` in markdown."
  [body]
  (kindly/hide-code (kind/md (str "::: {.column-margin}\n" body "\n:::"))))

(defn tabs
  "Tabs for parallel variants of one shape. `level` - the heading level of the tab titles, one below the enclosing
  section (e.g. 4 inside a `###` section); `panels` - `[title & items]`, items are markdown strings and kindly values."
  [level & panels]
  (let [hashes (apply str (repeat level "#"))]
    (kind/fragment
     (concat [(kind/md "::: {.panel-tabset}")]
             (mapcat (fn [[title & items]]
                       (cons (kind/md (str hashes " " title))
                             (map (fn [item] (if (string? item) (kind/md item) item)) items)))
                     panels)
             [(kind/md ":::")]))))

(def ^:private parameter-columns
  [[:name "Parameter"] [:meaning "Meaning"] [:values "Allowed values"] [:orthogonal "Orthogonal for"]])

(defn parameters
  "The table \"Parameters\": every argument of the topic's functions with its mathematical meaning. `rows` - maps of
  markdown strings `{:name :meaning :values :orthogonal}`; `:name` and `:meaning` are required, a column of another
  key is shown only when some row has it (`:orthogonal` - the range where the family is orthogonal)."
  [rows]
  (let [columns (filter (fn [[k]] (or (#{:name :meaning} k) (some k rows))) parameter-columns)]
    (kindly/hide-code
     (kind/md (str "| " (str/join " | " (map second columns)) " |\n"
                   "|" (str/join "|" (repeat (count columns) ":--")) "|\n"
                   (str/join "\n" (map (fn [row] (str "| " (str/join " | " (map (fn [[k]] (get row k "")) columns)) " |"))
                                       rows)))))))

(defn table
  "A table of markdown cells, code hidden: `header` - the column titles, `rows` - vectors of cells (a string as it is,
  anything else printed with `str`). For decision tables and error tables; datasets use
  [[fastmath.dev.clay.data/data-table]]. Option `:widths` - relative column widths, one number per column (e.g.
  `[3 1 2]`); Quarto otherwise gives the columns of a table with long cells equal widths, so short keywords wrap."
  ([header rows] (table header rows nil))
  ([header rows {:keys [widths]}]
   (let [cell (fn [v] (if (string? v) v (str v)))
         total (double (reduce + (or widths [1])))
         separator (if widths
                     (map (fn [w] (str ":" (apply str (repeat (m/long-max 1 (m/round (m// (m/* 72.0 (double w)) total))) "-")))) widths)
                     (repeat (count header) ":--"))]
     (kindly/hide-code
      (kind/md (str "| " (str/join " | " header) " |\n"
                    "|" (str/join "|" separator) "|\n"
                    (str/join "\n" (map (fn [row] (str "| " (str/join " | " (map cell row)) " |")) rows))))))))

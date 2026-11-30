(ns fastmath.dev.clay.book
  "Devices of the fastmath book chapters, one helper per device of the style contract (Obsidian
  `Topics/Fastmath/Book/Style Contract`): the \"Defined functions\" callout with the registry of home topics, examples,
  warnings, possible issues, margin notes, tabs and parameter tables. Definitions are plain text of the chapter.

  A chapter starts with [[chapter!]], which names its namespace and clears its registry; each [[defined-functions]]
  call registers the home topic of its functions, which [[fastmath.dev.clay.reference/reference]] uses to group the
  reference and to list the public vars no topic covers. Markdown arguments are strings: LaTeX needs doubled
  backslashes (`\"$\\\\alpha$\"`). Lists in markdown are written as lists, not as sentences joined with commas or
  semicolons."
  (:require [clojure.string :as str]
            [scicloj.kindly.v4.kind :as kind]
            [scicloj.kindly.v4.api :as kindly]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

;; registry

(defonce ^:private registry (atom {}))

(def ^:private current-chapter (atom nil))

(defn chapter!
  "Starts a chapter documenting the namespace `ns-sym`: clears its registry of home topics. Returns a hidden value."
  [ns-sym]
  (require ns-sym)
  (reset! current-chapter ns-sym)
  (swap! registry assoc ns-sym {:topics [] :homes {}})
  (kind/hidden nil))

(defn chapter-ns
  "The namespace of the current chapter; throws when [[chapter!]] was not called."
  []
  (or @current-chapter (throw (ex-info "No chapter started, call `chapter!` first" {}))))

(defn topics
  "The registered topics of the namespace `ns-sym` in chapter order: a vector of `[topic [var-symbols]]`."
  [ns-sym]
  (get-in @registry [ns-sym :topics]))

(defn anchor
  "The HTML id of the reference entry of the var named `sym` (a symbol or a string)."
  [sym]
  (str "ref-" (munge (name sym))))

(defn- register!
  [ns-sym topic syms]
  (let [publics (ns-publics ns-sym)]
    (doseq [s syms]
      (when-not (contains? publics s)
        (throw (ex-info (str "`" s "` is not a public var of " ns-sym) {:topic topic :symbol s})))
      (when-let [home (get-in @registry [ns-sym :homes s])]
        (when (not= home topic)
          (throw (ex-info (str "`" s "` already has the home topic \"" home "\"") {:topic topic :symbol s})))))
    (swap! registry update ns-sym
           (fn [{:keys [topics homes]}]
             {:topics (if (some #(= topic (first %)) topics)
                        (mapv (fn [[t vs]] (if (= t topic) [t (vec (distinct (concat vs syms)))] [t vs])) topics)
                        (conj topics [topic (vec syms)]))
              :homes (into homes (map (fn [s] [s topic])) syms)}))))

;; devices

(defn- callout-md
  ([kind title body] (callout-md kind title body nil))
  ([kind title body extra]
   (str "::: {.callout-" kind (when extra (str " " extra)) " title=\"" title "\"}\n" body "\n:::")))

(defn- function-links
  [syms]
  (str/join "\n" (map (fn [s] (str "- [`" s "`](#" (anchor s) ")")) syms)))

(defn defined-functions
  "The callout \"Defined functions\" of a topic as a list of links to the reference entries; registers `topic` as the
  home topic of the functions.

  `functions` - a vector of unqualified symbols of the chapter namespace, or, for a long list, a vector of
  `[group-label symbols]` pairs shown side by side (at most 4 columns). A symbol that is not a public var of the
  namespace, or that already has another home topic, throws."
  [topic functions]
  (let [ns-sym (chapter-ns)
        grouped? (vector? (first functions))
        syms (if grouped? (vec (mapcat second functions)) functions)]
    (register! ns-sym topic syms)
    (kindly/hide-code
     (kind/md (callout-md "tip" "Defined functions"
                          (if grouped?
                            (str "::: {layout-ncol=" (min 4 (count functions)) "}\n"
                                 (str/join "\n\n" (map (fn [[label group]]
                                                         (str "::: {}\n**" label "**\n\n" (function-links group) "\n:::"))
                                                       functions))
                                 "\n:::")
                            (function-links syms)))))))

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

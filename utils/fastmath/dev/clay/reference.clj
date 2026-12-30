(ns fastmath.dev.clay.reference
  "The reference part of a fastmath book page: every var of the page's home topics (see [[fastmath.dev.clay.homes]])
  with its arglists, its docstring and a link to its source, grouped by topic in page order. The reference of an
  overview page (a top-level chapter or the first page of a part) starts with a \"Not covered\" warning listing the
  public vars of its namespaces that no page covers (a finished book has none) and the namespace docstrings."
  (:require [clojure.string :as str]
            [scicloj.kindly.v4.kind :as kind]
            [scicloj.kindly.v4.api :as kindly]
            [fastmath.core :as m]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.homes :as homes]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(def source-root
  "The root of the source links (switched to the release branch when it is published)."
  "https://github.com/generateme/fastmath/tree/master/src/")

(defn- link-target
  "A markdown link for a `[[target]]` of a docstring of a var of `ns-sym`: the reference entry of a var with a home
  topic (unqualified targets are vars of `ns-sym`), otherwise the name as code."
  [homes from-path ns-sym target]
  (let [sym (symbol target)
        qualified (if (namespace sym) sym (symbol (name ns-sym) target))]
    (if-let [link (homes/href homes qualified from-path)]
      (str "[`" target "`](" link ")")
      (str "`" target "`"))))

(defn- docstring->md
  "The docstring as markdown: the two-space indentation of continuation lines removed, `[[x]]` links resolved."
  [homes from-path ns-sym doc]
  (-> doc
      (str/replace #"\n  " "\n")
      (str/replace #"\[\[(.+?)\]\]" (fn [[_ target]] (link-target homes from-path ns-sym target)))))

(defn- nest-headings
  "The markdown `md` with its headings moved below a heading of the level `level - 1`: the shallowest heading level
  becomes `level`, the next one `level + 1` and so on (at most 6)."
  [md ^long level]
  (let [heading #"(?m)^(#{1,6})(?= )"
        depths (sort (distinct (map (comp count second) (re-seq heading md))))
        nested (into {} (map-indexed (fn [^long i depth] [depth (m/long-min 6 (m/long-add level i))]) depths))]
    (str/replace md heading (fn [[_ hashes]] (str/join (repeat (nested (count hashes)) "#"))))))

(defn- entry
  [homes from-path {:keys [sym written]}]
  (let [ns-sym (symbol (namespace sym))
        v (resolve sym)
        {:keys [arglists doc file line macro const deprecated]} (meta v)]
    (str "##### `" written "`"
         (when macro " ^macro^") (when const " ^const^") (when deprecated " ^deprecated^")
         " {#" (homes/anchor sym) " .reference-entry}\n\n"
         (when (string? deprecated) (str "*Deprecated: " deprecated "*\n\n"))
         (when const (str "`" written " = " (pr-str (var-get v)) "`\n\n"))
         (when arglists
           (str "::: {.reference-arglists}\n"
                (str/join "\n" (map (fn [args] (str "`" (pr-str (cons written args)) "`  ")) arglists))
                "\n:::\n\n"))
         (when doc (str (docstring->md homes from-path ns-sym doc) "\n\n"))
         (when (and file line)
           (str "[source](" source-root file "#L" line "){.reference-source}\n")))))

(defn uncovered
  "Public vars of the namespace `ns-sym` without a home topic on any page, sorted; vars marked `:no-doc` are skipped."
  ([ns-sym] (uncovered (homes/homes) ns-sym))
  ([homes ns-sym]
   (sort (keep (fn [[sym v]] (when-not (or (:no-doc (meta v)) (homes (symbol (name ns-sym) (name sym)))) sym))
               (ns-publics ns-sym)))))

(defn reference
  "The reference of the current page (see [[fastmath.dev.clay.book/chapter!]]): on an overview page a \"Not covered\"
  warning when some public var of its namespaces has no home topic and the namespace docstrings (under a heading per
  namespace when there are several, their own headings nested below it), then for each topic a `###` heading and the entries (`#####` headings) of its
  vars in the order of their \"Defined functions\" callout. Topics and entries form the tree of the table of
  contents."
  []
  (let [{:keys [path overview? namespaces topics]} (book/current-page)
        homes (homes/homes)
        missing (when overview? (mapcat (fn [ns-sym] (map #(symbol (name ns-sym) (name %)) (uncovered homes ns-sym)))
                                        namespaces))
        several? (< 1 (count namespaces))]
    (kindly/hide-code
     (kind/md
      (str/join
       "\n\n"
       (concat
        (when (seq missing)
          [(str "::: {.callout-warning title=\"Not covered\"}\nNo page lists:\n\n"
                (str/join "\n" (map #(str "- `" % "`") missing)) "\n:::")])
        (when overview?
          (mapcat (fn [ns-sym]
                    (when-let [doc (:doc (meta (the-ns ns-sym)))]
                      (concat (when several? [(str "### `" ns-sym "` {.unnumbered}")])
                              [(nest-headings (docstring->md homes path ns-sym doc) (if several? 4 3))])))
                  namespaces))
        (mapcat (fn [[topic entries]]
                  (cons (str "### " topic " {.unnumbered}") (map (partial entry homes path) entries)))
                topics)))))))

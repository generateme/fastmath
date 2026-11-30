(ns fastmath.dev.clay.homes
  "Home topics of the documented public vars across the whole book, read from the chapter sources without evaluating
  them, so one-page builds see every page.

  A page is a chapter file of `clay/chapters.edn` (Clay's `:base-source-path`) that calls
  [[fastmath.dev.clay.book/chapter!]]. Its `chapter!` form names the documented namespaces (the first one is the
  page's default for unqualified symbols), each `defined-functions` form names a topic and its vars. A symbol is
  qualified by an alias of the page's `ns` form, a full namespace name or, unqualified, the default namespace.
  The overview of a namespace is a top-level chapter or the first chapter of a part: its reference holds the
  namespace docstrings and the vars no page covers."
  (:require [clojure.edn :as edn]
            [clojure.java.io :as io]
            [clojure.string :as str]
            [clojure.walk :as walk])
  (:import [java.io PushbackReader]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(def ^:private source-root "clay/")

(defn- chapter-entries
  "Chapter paths of `clay/chapters.edn` in order, each `{:path :overview?}`: overview - top-level or first of a part."
  []
  (mapcat (fn [entry]
            (if (map? entry)
              (map-indexed (fn [i path] {:path path :overview? (zero? (long i))}) (:chapters entry))
              [{:path entry :overview? true}]))
          (edn/read-string (slurp (io/file source-root "chapters.edn")))))

(defn- read-forms
  [path]
  (with-open [r (PushbackReader. (io/reader (io/file source-root path)))]
    (binding [*read-eval* false]
      (let [eof (Object.)]
        (loop [forms []]
          (let [form (read {:eof eof :read-cond :allow} r)]
            (if (identical? eof form) forms (recur (conj forms form)))))))))

(defn- unquote-all
  "The form with every `(quote x)` replaced by `x`."
  [form]
  (walk/prewalk (fn [x] (if (and (seq? x) (= 'quote (first x))) (second x) x)) form))

(defn- call-of?
  [form fname]
  (and (seq? form) (symbol? (first form)) (= fname (name (first form)))))

(defn- aliases
  "Alias -> namespace symbol of the `:require` clause of the `ns` form `ns-form`."
  [ns-form]
  (into {} (for [clause (rest ns-form)
                 :when (and (seq? clause) (= :require (first clause)))
                 spec (rest clause)
                 :when (vector? spec)
                 :let [{alias :as} (apply hash-map (rest spec))]
                 :when alias]
             [alias (first spec)])))

(defn- qualify
  [aliases default-ns sym]
  (if-let [prefix (namespace sym)]
    (symbol (name (get aliases (symbol prefix) (symbol prefix))) (name sym))
    (symbol (name default-ns) (name sym))))

(defn- scan-page
  "The page of the chapter file `path`, nil when it does not call `chapter!`:
  `{:path :ns :overview? :namespaces :topics}`; topics in page order, `[topic [{:sym :written}]]` (qualified and as
  written)."
  [{:keys [path overview?]}]
  (when (str/includes? (slurp (io/file source-root path)) "chapter!")
    (let [forms (read-forms path)
          ns-form (first (filter #(call-of? % "ns") forms))
          als (aliases ns-form)
          namespaces (vec (some #(when (call-of? % "chapter!") (unquote-all (rest %))) forms))
          default-ns (first namespaces)
          topics (for [form forms
                       :when (call-of? form "defined-functions")
                       :let [[topic functions] (unquote-all (rest form))
                             written (if (vector? (first functions)) (mapcat second functions) functions)]]
                   [topic (mapv (fn [s] {:sym (qualify als default-ns s) :written s}) written)])]
      {:path path
       :ns (second ns-form)
       :overview? overview?
       :namespaces namespaces
       :topics (reduce (fn [acc [topic entries]]
                         (if-let [i (first (keep-indexed (fn [i [t]] (when (= t topic) i)) acc))]
                           (update-in acc [i 1] (comp vec distinct into) entries)
                           (conj acc [topic entries])))
                       [] topics)})))

(defn pages
  "Every page of the book in chapter order, see [[scan-page]]."
  []
  (vec (keep scan-page (chapter-entries))))

(defn page
  "The page whose `ns` form names `page-ns`; throws when there is none."
  [page-ns]
  (or (some #(when (= page-ns (:ns %)) %) (pages))
      (throw (ex-info (str "No chapter of clay/chapters.edn is the page " page-ns " (with a `chapter!` call)")
                      {:page page-ns}))))

(defn homes
  "Qualified var symbol -> `{:path :topic}` of its home topic over all pages. A var listed by two topics throws."
  []
  (reduce (fn [acc {:keys [path topics]}]
            (reduce (fn [acc [topic entries]]
                      (reduce (fn [acc {:keys [sym]}]
                                (if-let [home (and (not= {:path path :topic topic} (acc sym)) (acc sym))]
                                  (throw (ex-info (str "`" sym "` has two home topics: \"" (:topic home) "\" in "
                                                       (:path home) " and \"" topic "\" in " path)
                                                  {:symbol sym :homes [home {:path path :topic topic}]}))
                                  (assoc acc sym {:path path :topic topic})))
                              acc entries))
                    acc topics))
          {} (pages)))

(defn html-file
  "The HTML file Clay renders the chapter `path` into, e.g. `interpolation/one_d.clj` -> `interpolation.one_d.html`."
  [path]
  (-> path (str/replace #"\.clj$" ".html") (str/replace "/" ".")))

(defn anchor
  "The HTML id of the reference entry of the qualified var symbol `sym`."
  [sym]
  (str "ref-" (str/replace (namespace sym) "." "-") "--" (munge (name sym))))

(defn href
  "The link to the reference entry of the qualified var symbol `sym` from the page `from-path`: `#id` on the same page,
  `file.html#id` on another one; nil for a var without a home topic."
  ([sym from-path] (href (homes) sym from-path))
  ([homes sym from-path]
   (when-let [{:keys [path]} (homes sym)]
     (str (when (not= path from-path) (html-file path)) "#" (anchor sym)))))

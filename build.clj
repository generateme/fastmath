(ns build
  "Compiles, tests, documents, builds, installs and deploys fastmath.

  clojure -T:build compile-java [:force true]       ; Java sources into target/classes (only when stale)
  clojure -T:build test [:ns ns] [:var ns/var] [:aliases '[:1.10]']
  clojure -T:build clay [:serve true] [:port 1971]  ; Clay book into docs/clay
  clojure -T:build jar                              ; target/fastmath-<version>.jar with its pom
  clojure -T:build install                          ; the jar into the local Maven repository (~/.m2)
  clojure -T:build deploy                           ; the jar, signed, to Clojars
  clojure -T:build clean                            ; remove target/

  `test` and `clay` compile the Java sources first, then run `clojure -M:<aliases>:<alias>` in a child
  process (the alias' `:main-opts` and `:jvm-opts` apply as in a manual run) and fail when it exits non-zero.
  `:aliases` adds aliases in front, e.g. a Clojure version: `:1.10`, `:1.11`, `:1.12`, `:1.13`.

  Secrets stay outside the repository. Clojars credentials (the username and a deploy token) come from the
  environment variables `CLOJARS_USERNAME` and `CLOJARS_PASSWORD`, else from the `clojars` server entry of
  `~/.m2/settings.xml`. Deploy signs the jar and the pom with gpg's default key (the only secret key, or `default-key`
  in `~/.gnupg/gpg.conf`), asking for its passphrase. Deploy refuses uncommitted changes to tracked files: the pom's
  scm tag is the HEAD commit.

  `project.clj` is a frozen backup: the version below is the only one maintained."
  (:refer-clojure :exclude [test])
  (:require [clojure.java.io :as io]
            [clojure.string :as str]
            [clojure.tools.build.api :as b]
            [deps-deploy.deps-deploy :as dd]))

(def lib 'generateme/fastmath)
(def version "3.0.0-alpha10-SNAPSHOT")
(def ^:private java-src-dirs ["src" "LBFGSBJava/src"])
(def ^:private java-class-dir "target/classes") ;; on deps.edn `:paths`, shared with lein
(def ^:private jar-class-dir "target/jar") ;; jar staging, kept off the classpath
(def ^:private jar-file (format "target/%s-%s.jar" (name lib) version))

(def ^:private pom-data
  [[:description "Fast and primitive math library"]
   [:url "https://github.com/generateme/fastmath"]
   [:licenses
    [:license
     [:name "The MIT Licence"]
     [:url "https://opensource.org/licenses/MIT"]]]])

;; Java

(defn- java-sources
  "`[source-dir java-file]` pairs of the Java sources; `package-info.java` and `module-info.java` (no class of their own
  name) are left out."
  []
  (for [dir java-src-dirs
        :let [source-dir (io/file dir)]
        :when (.isDirectory source-dir)
        ^java.io.File java-file (file-seq source-dir)
        :let [file-name (.getName java-file)]
        :when (and (.isFile java-file)
                   (str/ends-with? file-name ".java")
                   (not (#{"package-info.java" "module-info.java"} file-name)))]
    [source-dir java-file]))

(defn- class-file
  "The class file `javac` writes for the top-level class of `java-file` (a source under `source-dir`)."
  ^java.io.File [^java.io.File source-dir ^java.io.File java-file]
  (let [relative-path (str (.relativize (.toPath source-dir) (.toPath java-file)))]
    (io/file java-class-dir (str/replace relative-path #"\.java$" ".class"))))

(defn- java-stale?
  "True when some Java source has no class file of its own name in `java-class-dir` or is newer than it. Class files
  without a source (of deleted or renamed sources) are ignored."
  [sources]
  (boolean (some (fn [[source-dir ^java.io.File java-file]]
                   (let [class-file (class-file source-dir java-file)]
                     (or (not (.exists class-file))
                         (> (.lastModified java-file) (.lastModified class-file)))))
                 sources)))

(defn- with-compile-lock
  "Calls `f` holding an exclusive lock on `target/compile-java.lock`: concurrent builds compile one at a time, and a
  waiting build then finds the classes up to date."
  [f]
  (let [lock-file (io/file "target" "compile-java.lock")]
    (io/make-parents lock-file)
    (with-open [channel (java.nio.channels.FileChannel/open (.toPath lock-file)
                                                            (into-array java.nio.file.OpenOption
                                                                        [java.nio.file.StandardOpenOption/CREATE
                                                                         java.nio.file.StandardOpenOption/WRITE]))
                _lock (.lock channel)]
      (f))))

(defn compile-java
  "Compiles the Java sources (`src`, `LBFGSBJava/src`) for Java 8 into `target/classes` when a source is newer than
  its class file (or the class file is missing), or always with `:force true`. Classes of deleted sources stay until
  `clean`."
  [{:keys [force] :as opts}]
  (with-compile-lock
    (fn []
      (let [sources (java-sources)]
        (cond
          (empty? sources) (println "No Java sources")
          (or force (java-stale? sources)) (do (b/javac {:src-dirs java-src-dirs
                                                          :class-dir java-class-dir
                                                          :basis (b/create-basis {})
                                                          :javac-opts ["--release" "8" "-Xlint:unchecked"]})
                                               (println "Compiled" (count sources) "Java sources into" java-class-dir))
          :else (println "Java classes up to date")))))
  opts)

;; tasks run in a child process

(defn- as-coll
  "`x` as a vector: nil is empty, a sequential is itself, anything else is one element."
  [x]
  (cond (nil? x) [] (sequential? x) (vec x) :else [x]))

(defn- run-alias-main
  "Compiles the Java sources, then runs `clojure -M<aliases><alias> <args>` (the alias' `:main-opts`) and throws
  when it exits non-zero. `aliases` (extra aliases in front of `alias`) is a keyword or a sequence of keywords."
  [alias aliases args]
  (let [aliases (conj (as-coll aliases) alias)]
    (when-not (every? keyword? aliases)
      (throw (ex-info (str "Aliases should be keywords, got " (pr-str aliases)) {:aliases aliases})))
    (compile-java {})
    (let [command (into ["clojure" (str "-M" (str/join aliases))] args)
          {:keys [exit]} (b/process {:command-args command})]
      (when-not (zero? exit)
        (throw (ex-info (str (str/join " " command) " exited with " exit) {:command command :exit exit}))))))

(defn test
  "Runs the tests (`:test` alias, cognitect test-runner): all of them, or the namespaces `:ns` and the vars `:var`
  (a symbol or a vector of symbols each)."
  [{:keys [aliases] namespaces :ns vars :var :as opts}]
  (run-alias-main :test aliases (concat (mapcat #(vector "-n" (str %)) (as-coll namespaces))
                                        (mapcat #(vector "-v" (str %)) (as-coll vars))))
  opts)

(defn clay
  "Builds the Clay book (`:clay` alias, `book.build`) into `docs/clay`; with `:serve true` (or a `:port`) Clay keeps
  serving it until stopped."
  [{:keys [serve port] :as opts}]
  (run-alias-main :clay nil (if (or serve port) (cond-> ["serve"] port (conj (str port))) []))
  opts)

;; jar, install, deploy

(defn clean
  "Removes `target/` (lein's output included)."
  [opts]
  (b/delete {:path "target"})
  opts)

(defn jar
  "Builds the jar from a clean `target/`: Clojure and Java sources, Java 8 classes and resources, and its pom (the
  dependencies of deps.edn without Clojure)."
  [opts]
  (clean opts)
  (compile-java {})
  (let [basis (b/create-basis {})]
    (b/write-pom {:class-dir jar-class-dir :lib lib :version version
                  :basis (update basis :libs dissoc 'org.clojure/clojure)
                  :src-pom :none ;; never the lein-generated pom.xml in the project root
                  :src-dirs ["src"] ;; a pom has one sourceDirectory; LBFGSBJava/src is still in the jar
                  :resource-dirs ["resources"] :pom-data pom-data
                  :scm {:url "https://github.com/generateme/fastmath"
                        :connection "scm:git:https://github.com/generateme/fastmath.git"
                        :developerConnection "scm:git:ssh://git@github.com/generateme/fastmath.git"
                        :tag (b/git-process {:git-args "rev-parse HEAD"})}})
    (b/copy-dir {:src-dirs (conj java-src-dirs "resources" java-class-dir) :target-dir jar-class-dir})
    (b/jar {:class-dir jar-class-dir :jar-file jar-file :main 'clojure.main}))
  (println "Built" jar-file)
  opts)

(defn install
  "Builds the jar and installs it into the local Maven repository."
  [opts]
  (jar opts)
  (b/install {:basis (b/create-basis {}) :lib lib :version version :jar-file jar-file :class-dir jar-class-dir})
  (println "Installed" lib version)
  opts)

(defn- settings-credentials?
  "Tests whether `~/.m2/settings.xml` has a `clojars` server entry."
  []
  (let [f (io/file (System/getProperty "user.home") ".m2" "settings.xml")]
    (and (.exists f) (re-find #"<id>\s*clojars\s*</id>" (slurp f)))))

(defn- repository
  "The deps-deploy `:repository` option: `nil` (deps-deploy reads the environment variables) or `\"clojars\"` (the
  settings.xml server entry); throws when neither holds credentials."
  []
  (cond
    (and (System/getenv "CLOJARS_USERNAME") (System/getenv "CLOJARS_PASSWORD")) nil
    (settings-credentials?) "clojars"
    :else (throw (ex-info (str "No Clojars credentials: set CLOJARS_USERNAME and CLOJARS_PASSWORD, or add a clojars "
                               "server to ~/.m2/settings.xml")
                          {}))))

(defn- ensure-committed!
  "Throws unless git reports no uncommitted changes to tracked files (untracked files are allowed)."
  []
  (let [{:keys [exit out]} (b/process {:command-args ["git" "status" "--porcelain" "--untracked-files=no"]
                                       :out :capture :err :ignore})]
    (cond
      (not (zero? exit)) (throw (ex-info "Cannot read git status" {:exit exit}))
      (not (str/blank? out)) (throw (ex-info (str "Uncommitted changes to tracked files (the pom's scm tag would not "
                                                  "match the jar), commit them first:\n" out)
                                             {:changes out})))))

(defn deploy
  "Builds the jar and deploys it, signed with gpg, to Clojars; refuses uncommitted changes to tracked files."
  [opts]
  (let [repo (repository)]
    (when (str/blank? (:out (b/process {:command-args ["gpg" "--list-secret-keys"] :out :capture :err :ignore})))
      (throw (ex-info "No gpg secret key to sign with" {})))
    (ensure-committed!)
    (jar opts)
    (dd/deploy (cond-> {:installer :remote
                        :artifact (b/resolve-path jar-file)
                        :pom-file (b/pom-path {:lib lib :class-dir jar-class-dir})
                        :sign-releases? true}
                 repo (assoc :repository repo))))
  opts)

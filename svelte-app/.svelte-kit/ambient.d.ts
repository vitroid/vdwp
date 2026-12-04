
// this file is generated — do not edit it


/// <reference types="@sveltejs/kit" />

/**
 * Environment variables [loaded by Vite](https://vitejs.dev/guide/env-and-mode.html#env-files) from `.env` files and `process.env`. Like [`$env/dynamic/private`](https://svelte.dev/docs/kit/$env-dynamic-private), this module cannot be imported into client-side code. This module only includes variables that _do not_ begin with [`config.kit.env.publicPrefix`](https://svelte.dev/docs/kit/configuration#env) _and do_ start with [`config.kit.env.privatePrefix`](https://svelte.dev/docs/kit/configuration#env) (if configured).
 * 
 * _Unlike_ [`$env/dynamic/private`](https://svelte.dev/docs/kit/$env-dynamic-private), the values exported from this module are statically injected into your bundle at build time, enabling optimisations like dead code elimination.
 * 
 * ```ts
 * import { API_KEY } from '$env/static/private';
 * ```
 * 
 * Note that all environment variables referenced in your code should be declared (for example in an `.env` file), even if they don't have a value until the app is deployed:
 * 
 * ```
 * MY_FEATURE_FLAG=""
 * ```
 * 
 * You can override `.env` values from the command line like so:
 * 
 * ```sh
 * MY_FEATURE_FLAG="enabled" npm run dev
 * ```
 */
declare module '$env/static/private' {
	export const ANTIGRAVITY_AGENT: string;
	export const NVM_INC: string;
	export const MANPATH: string;
	export const NODE: string;
	export const SSL_CERT_FILE: string;
	export const ANTIGRAVITY_CONVERSATION_ID: string;
	export const INIT_CWD: string;
	export const GEM_HOME: string;
	export const NVM_CD_FLAGS: string;
	export const PYENV_ROOT: string;
	export const TERM: string;
	export const SHELL: string;
	export const CURL_CA_BUNDLE: string;
	export const TMPDIR: string;
	export const npm_config_global_prefix: string;
	export const ANTIGRAVITY_APP_DATA_DIR: string;
	export const COLOR: string;
	export const SERVER_AUTHORIZATION_ENABLED_ASK_TO_USE: string;
	export const AWS_CA_BUNDLE: string;
	export const npm_config_noproxy: string;
	export const GIT_SSL_CAINFO: string;
	export const npm_config_local_prefix: string;
	export const GIT_EDITOR: string;
	export const http_proxy: string;
	export const NVM_DIR: string;
	export const USER: string;
	export const GRPC_DEFAULT_SSL_ROOTS_FILE_PATH: string;
	export const COMMAND_MODE: string;
	export const npm_config_globalconfig: string;
	export const REQUESTS_CA_BUNDLE: string;
	export const __CF_USER_TEXT_ENCODING: string;
	export const npm_execpath: string;
	export const npm_config_cafile: string;
	export const PAGER: string;
	export const ANTIGRAVITY_LS_VERSION: string;
	export const LSCOLORS: string;
	export const PIP_CERT: string;
	export const PATH: string;
	export const RPC_PROXY_DEST_OVERRIDE: string;
	export const npm_package_json: string;
	export const npm_config_engine_strict: string;
	export const npm_config_userconfig: string;
	export const npm_config_init_module: string;
	export const __CFBundleIdentifier: string;
	export const npm_command: string;
	export const PWD: string;
	export const RPC_PROXY_HEADER_AS_EXTENSION: string;
	export const ANTIGRAVITY_SOURCE_METADATA: string;
	export const npm_lifecycle_event: string;
	export const EDITOR: string;
	export const npm_package_name: string;
	export const LANG: string;
	export const AGY_REQUIRE_AUTHENTICATED_UI_BOOTSTRAP: string;
	export const CHROME_DEVTOOLS_MCP_NO_USAGE_STATISTICS: string;
	export const npm_config_npm_version: string;
	export const XPC_FLAGS: string;
	export const ANTIGRAVITY_CSRF_TOKEN: string;
	export const RUBY_ENGINE: string;
	export const npm_config_node_gyp: string;
	export const https_proxy: string;
	export const HTTPS_PROXY: string;
	export const npm_package_version: string;
	export const XPC_SERVICE_NAME: string;
	export const SHLVL: string;
	export const PYENV_SHELL: string;
	export const HOME: string;
	export const ANTIGRAVITY_TRAJECTORY_ID: string;
	export const ANTIGRAVITY_LS_ADDRESS: string;
	export const CHROME_DEVTOOLS_MCP_JS: string;
	export const GEM_ROOT: string;
	export const HTTP_PROXY: string;
	export const npm_config_cache: string;
	export const LOGNAME: string;
	export const npm_lifecycle_script: string;
	export const CVS_RSH: string;
	export const ANTIGRAVITY_AGENTAPI_EXE: string;
	export const GEM_PATH: string;
	export const CHROME_DEVTOOLS_MCP_NO_CONFIG_DISCOVERY: string;
	export const RUBY_ROOT: string;
	export const NVM_BIN: string;
	export const npm_config_user_agent: string;
	export const RPC_DEFAULT_CAN_USE_UDP: string;
	export const ANTIGRAVITY_PROJECT_ID: string;
	export const CHROME_DEVTOOLS_MCP_NO_UPDATE_CHECKS: string;
	export const RUBYOPT: string;
	export const OSLogRateLimit: string;
	export const GIT_PAGER: string;
	export const RUBY_VERSION: string;
	export const NODE_EXTRA_CA_CERTS: string;
	export const npm_node_execpath: string;
	export const npm_config_prefix: string;
	export const _: string;
	export const NODE_ENV: string;
}

/**
 * Similar to [`$env/static/private`](https://svelte.dev/docs/kit/$env-static-private), except that it only includes environment variables that begin with [`config.kit.env.publicPrefix`](https://svelte.dev/docs/kit/configuration#env) (which defaults to `PUBLIC_`), and can therefore safely be exposed to client-side code.
 * 
 * Values are replaced statically at build time.
 * 
 * ```ts
 * import { PUBLIC_BASE_URL } from '$env/static/public';
 * ```
 */
declare module '$env/static/public' {
	
}

/**
 * This module provides access to runtime environment variables, as defined by the platform you're running on. For example if you're using [`adapter-node`](https://github.com/sveltejs/kit/tree/main/packages/adapter-node) (or running [`vite preview`](https://svelte.dev/docs/kit/cli)), this is equivalent to `process.env`. This module only includes variables that _do not_ begin with [`config.kit.env.publicPrefix`](https://svelte.dev/docs/kit/configuration#env) _and do_ start with [`config.kit.env.privatePrefix`](https://svelte.dev/docs/kit/configuration#env) (if configured).
 * 
 * This module cannot be imported into client-side code.
 * 
 * ```ts
 * import { env } from '$env/dynamic/private';
 * console.log(env.DEPLOYMENT_SPECIFIC_VARIABLE);
 * ```
 * 
 * > [!NOTE] In `dev`, `$env/dynamic` always includes environment variables from `.env`. In `prod`, this behavior will depend on your adapter.
 */
declare module '$env/dynamic/private' {
	export const env: {
		ANTIGRAVITY_AGENT: string;
		NVM_INC: string;
		MANPATH: string;
		NODE: string;
		SSL_CERT_FILE: string;
		ANTIGRAVITY_CONVERSATION_ID: string;
		INIT_CWD: string;
		GEM_HOME: string;
		NVM_CD_FLAGS: string;
		PYENV_ROOT: string;
		TERM: string;
		SHELL: string;
		CURL_CA_BUNDLE: string;
		TMPDIR: string;
		npm_config_global_prefix: string;
		ANTIGRAVITY_APP_DATA_DIR: string;
		COLOR: string;
		SERVER_AUTHORIZATION_ENABLED_ASK_TO_USE: string;
		AWS_CA_BUNDLE: string;
		npm_config_noproxy: string;
		GIT_SSL_CAINFO: string;
		npm_config_local_prefix: string;
		GIT_EDITOR: string;
		http_proxy: string;
		NVM_DIR: string;
		USER: string;
		GRPC_DEFAULT_SSL_ROOTS_FILE_PATH: string;
		COMMAND_MODE: string;
		npm_config_globalconfig: string;
		REQUESTS_CA_BUNDLE: string;
		__CF_USER_TEXT_ENCODING: string;
		npm_execpath: string;
		npm_config_cafile: string;
		PAGER: string;
		ANTIGRAVITY_LS_VERSION: string;
		LSCOLORS: string;
		PIP_CERT: string;
		PATH: string;
		RPC_PROXY_DEST_OVERRIDE: string;
		npm_package_json: string;
		npm_config_engine_strict: string;
		npm_config_userconfig: string;
		npm_config_init_module: string;
		__CFBundleIdentifier: string;
		npm_command: string;
		PWD: string;
		RPC_PROXY_HEADER_AS_EXTENSION: string;
		ANTIGRAVITY_SOURCE_METADATA: string;
		npm_lifecycle_event: string;
		EDITOR: string;
		npm_package_name: string;
		LANG: string;
		AGY_REQUIRE_AUTHENTICATED_UI_BOOTSTRAP: string;
		CHROME_DEVTOOLS_MCP_NO_USAGE_STATISTICS: string;
		npm_config_npm_version: string;
		XPC_FLAGS: string;
		ANTIGRAVITY_CSRF_TOKEN: string;
		RUBY_ENGINE: string;
		npm_config_node_gyp: string;
		https_proxy: string;
		HTTPS_PROXY: string;
		npm_package_version: string;
		XPC_SERVICE_NAME: string;
		SHLVL: string;
		PYENV_SHELL: string;
		HOME: string;
		ANTIGRAVITY_TRAJECTORY_ID: string;
		ANTIGRAVITY_LS_ADDRESS: string;
		CHROME_DEVTOOLS_MCP_JS: string;
		GEM_ROOT: string;
		HTTP_PROXY: string;
		npm_config_cache: string;
		LOGNAME: string;
		npm_lifecycle_script: string;
		CVS_RSH: string;
		ANTIGRAVITY_AGENTAPI_EXE: string;
		GEM_PATH: string;
		CHROME_DEVTOOLS_MCP_NO_CONFIG_DISCOVERY: string;
		RUBY_ROOT: string;
		NVM_BIN: string;
		npm_config_user_agent: string;
		RPC_DEFAULT_CAN_USE_UDP: string;
		ANTIGRAVITY_PROJECT_ID: string;
		CHROME_DEVTOOLS_MCP_NO_UPDATE_CHECKS: string;
		RUBYOPT: string;
		OSLogRateLimit: string;
		GIT_PAGER: string;
		RUBY_VERSION: string;
		NODE_EXTRA_CA_CERTS: string;
		npm_node_execpath: string;
		npm_config_prefix: string;
		_: string;
		NODE_ENV: string;
		[key: `PUBLIC_${string}`]: undefined;
		[key: `${string}`]: string | undefined;
	}
}

/**
 * Similar to [`$env/dynamic/private`](https://svelte.dev/docs/kit/$env-dynamic-private), but only includes variables that begin with [`config.kit.env.publicPrefix`](https://svelte.dev/docs/kit/configuration#env) (which defaults to `PUBLIC_`), and can therefore safely be exposed to client-side code.
 * 
 * Note that public dynamic environment variables must all be sent from the server to the client, causing larger network requests — when possible, use `$env/static/public` instead.
 * 
 * ```ts
 * import { env } from '$env/dynamic/public';
 * console.log(env.PUBLIC_DEPLOYMENT_SPECIFIC_VARIABLE);
 * ```
 */
declare module '$env/dynamic/public' {
	export const env: {
		[key: `PUBLIC_${string}`]: string | undefined;
	}
}

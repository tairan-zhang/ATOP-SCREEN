import { Alert, AlertContent, AlertIcon, AlertTitle } from "../../vendor/beui/components/motion/alert";

export function Prerequisite({ children }: { children: string }) {
  return <Alert className="prerequisite"><AlertIcon/><AlertContent><AlertTitle>{children}</AlertTitle></AlertContent></Alert>;
}

export function ErrorBanner({ message }: { message: string }) {
  return <Alert variant="destructive"><AlertIcon/><AlertContent><AlertTitle>{message}</AlertTitle></AlertContent></Alert>;
}
